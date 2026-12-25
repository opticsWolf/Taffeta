# A cutoff relative to launch weight, and where hero-bundle work goes

## 1. What was built

- `CutoffReference::{Absolute, Launch}` and `TraceConfig::cutoff_reference`.
  `TraceConfig::with_relative_cutoff()` selects `Launch`. `Absolute` is the
  default.
- Python: `TraceConfig.with_relative_cutoff()` and
  `TraceConfig.cutoff_reference`.
- A defect fix in the per-wavelength ledger of hero traces (section 4).
- Counting test `crates/taffeta-waveguide/tests/hero_counts.rs`.

`TraceConfig` gained a public field. Code outside the workspace that builds it
with a full struct literal, without `..`, no longer compiles.

## 2. The rule

With `Launch`, a branch is cut when its energy falls below
`energy_cutoff × launch weight`. Both policies keep their meaning at that level.
Truncation books the loss in `cutoff`. Roulette survives with probability
`E / level` and books the difference in `roulette_adjustment`.

| Traced thing | Launch weight |
|---|---|
| Plain ray | The launched `Ray::energy`. Each state of an unpolarized trace is its own launch. |
| Hero bundle | Each slot's own `weights[k]`. The bundle is cut when `max_k(w_k / w0_k)` is below `energy_cutoff`. |
| Split child | The launch weight of its wavelength, not the weight at the split. |
| `Terminate` survivor | The hero slot's launch weight times `N`, to match its weight. |
| Weight-window copy, roulette survivor | Unchanged from the parent. |
| Zero launch weight | The absolute rule. |

A single-wavelength ray and a slot of a bundle therefore stop at the same
fraction of their own light.

A whole bundle is cut only when every wavelength is below its own level. It is
then more lenient than N single traces for the weaker slots. So the dropped
share is not identical ray by ray while a bundle stays whole. It errs towards
keeping light.

Under weight windows and ray differentials the rule is the same. Weight windows
were already relative to the ray's input. `BeamConfig::energy_cutoff` (beams,
re-weighting) was already relative to the launch power. It is unchanged.

### Where `energy_cutoff` is used

| Consumer | Behaviour |
|---|---|
| Scalar and polarized loops (`trace.rs`), deterministic and roulette | Honour the option. |
| Control variates (`cv.rs`) | Honours the option. |
| Hero scalar and polarized loops (`hero.rs`) | Honour the option. |
| Guide pilot, `to_target`, sampled traces, differentials, weight windows | Go through the loops above, with the same config. |
| `taffeta-export` ray sets | Use the config passed in. |
| `BeamConfig` (beams, re-weighting, their Python) | Separate setting, already relative. |
| `prism_pupil` and the Python export helpers | Fixed absolute constants of their own. They take no `TraceConfig`. |

Nothing refuses the option, because nothing has to ignore it.

## 3. How it was checked

`crates/taffeta-waveguide/tests/relative_cutoff.rs`, nine tests. The pytest is
`crates/taffeta-py/tests/test_relative_cutoff.py`.

The numbers below are for the coated N-BK7 cascade: 256 bundles, total flux
256/8192, eight seeds, `max_depth` 16.

Absolute cutoff `1e-6`, colour density. The reported loss reproduces:

| N | Cutoff share | Delivered share | Y |
|---|---|---|---|
| 1 | 0.00000 | 0.50040 ± 0.00074 | 0.1835 ± 0.0037 |
| 4 | 0.00863 ± 0.00043 | 0.48733 ± 0.00176 | 0.1646 ± 0.0080 |
| 8 | 0.13951 ± 0.00331 | 0.35641 ± 0.00236 | 0.1026 ± 0.0025 |

Relative cutoff, radiometric density:

| `energy_cutoff` | Cutoff share N=1 | N=4 | N=8 |
|---|---|---|---|
| 0.06 | 0.00555 ± 0.00011 | 0.00559 ± 0.00004 | 0.00551 ± 0.00003 |
| 0.1 | 0.05760 ± 0.00018 | 0.05746 ± 0.00010 | 0.05746 ± 0.00008 |

The equality test uses the radiometric density. With the colour density the
weights `S/p` have a heavy tail, so a share is a noisy ratio estimate. There the
widths differed by more: at 0.1, 0.0487 ± 0.0010, 0.0539 ± 0.0025 and
0.0535 ± 0.0012.

Independent checks:

- A bare n = 2 plate against the closed form of its reflection series, with
  every child tested, at three source powers and four cutoffs.
- Relative at `eps` equals absolute at `eps × launch`, for scalar, polarized and
  control-variate traces.
- Roulette at the relative cutoff is unbiased over 96 seeds. Reference 0.37393,
  truncated at 0.1 gives 0.33618, roulette gives 0.37216 ± 0.00373.
- Scaling the source power leaves the relative shares unchanged.
- The per-slot ledger closes.

Checks on the whole workspace:

- `cargo fmt --all --check`, clippy with `-D warnings` and `cargo doc` with
  `-D warnings` are clean.
- `cargo test --workspace`: 1591 passed, 0 failed, 100 ignored.
- pytest without `test_overhead.py`: 297 passed and one new test failed, because
  its cutoff was so coarse that nothing reached the detector. With the cutoff
  lowered, that file passes (2 tests). The other files were not run again.
- `mypy --strict tests`: no issues in 30 files.

## 4. Defect found and fixed

Under `DispersionPolicy::Split`, a companion child carries its light in slot 0.
Its `delivered`, `absorbed`, `edge`, `cutoff`, `escaped` and
`roulette_adjustment` were booked in slot 0, not in its wavelength's slot. Only
the sums over slots were right.

They are now booked in the wavelength's own slot. This changes per-slot ledger
values of `Split` traces **with default settings**. It is the one intended
departure from bit-identical results. Detector hits are unchanged. Totals agree
up to the order of summation.

## 5. Where the work goes

### How it was counted

The counters are in the test: wrappers around the materials, the coatings and
the candidate search. The engine carries none. Run it with:

```bash
cargo test -p taffeta-waveguide --test hero_counts -- --nocapture
```

The cascade is the one of the `f7_hero_n_on_a_waveguide` bench, with its source,
cutoff `1e-9` and `max_depth` 16. "Ideal mirrors" is the same geometry with
ideal splitters in place of the thin films. The third scene is a bare N-SF11
prism with no coating at all. 256 bundles each, colour density, `Split`.

All figures are per bundle. "Searches" are scene searches. "Evaluations" are
interface evaluations, one per wavelength per surface interaction. "Whole" are
interactions met while the bundle still carried all N wavelengths.

Cascade, flat index (the same with thin films and ideal mirrors):

| N | Searches | Interactions | Evaluations | Mirror coating calls | Face coating calls | Whole | Splits |
|---|---|---|---|---|---|---|---|
| 1 | 13.07 | 12.07 | 12.07 | 4.00 | 4.00 | 12.07 | 0 |
| 2 | 13.07 | 12.07 | 24.14 | 7.99 | 7.99 | 12.07 | 0 |
| 4 | 13.07 | 12.07 | 48.28 | 15.98 | 15.98 | 12.07 | 0 |
| 8 | 13.07 | 12.07 | 96.56 | 31.97 | 31.97 | 12.07 | 0 |

Cascade, N-BK7 (the same with thin films and ideal mirrors):

| N | Searches | Interactions | Evaluations | Mirror coating calls | Face coating calls | Whole | Splits |
|---|---|---|---|---|---|---|---|
| 1 | 13.07 | 12.07 | 12.07 | 4.00 | 4.00 | 12.07 | 0 |
| 2 | 17.07 | 16.07 | 24.14 | 7.99 | 7.99 | 8.07 | 4 |
| 4 | 25.06 | 24.06 | 48.28 | 15.98 | 15.98 | 8.07 | 4 |
| 8 | 41.04 | 40.04 | 96.56 | 31.97 | 31.97 | 8.07 | 4 |

Bare N-SF11 prism:

| N | Searches | Interactions | Evaluations | Whole | Splits |
|---|---|---|---|---|---|
| 1 | 23.02 | 17.68 | 17.68 | 17.68 | 0 |
| 2 | 39.66 | 29.99 | 30.99 | 1.00 | 1 |
| 4 | 74.72 | 56.39 | 59.39 | 1.00 | 1 |
| 8 | 146.47 | 110.83 | 117.83 | 1.00 | 1 |

### How long bundles stay whole

- Cascade, flat index: always.
- Cascade, N-BK7: all through the plate. The four splits are the four exits
  through the top face, one per mirror. After a split, each child has only the
  detector left. The source enters through an open side, so there is no
  dispersive entry.
- Prism: only until the first face. Every bundle splits there.

### Shared and repeated work

Line numbers are for the scalar loop. The polarized loop has the same shape
from `hero.rs:1731`.

| Work | Where | While whole |
|---|---|---|
| Scene search | `hero.rs:1059` | Shared |
| Cutoff, depth and window tests, queue handling | `hero.rs:974` on | Shared |
| Media indices | `hero.rs:1087`, `scene.rs:298` | Per wavelength |
| Interaction (Snell, Fresnel, branch list) | `hero.rs:1081`–`1097` | Per wavelength |
| Coating power | `interaction.rs:154`, `coating.rs:485` | Per wavelength |
| Differential transfer and normals, when enabled | `hero.rs:1066`, `1111` | Per wavelength |
| Dispersion test and branch matching | `hero.rs:1152` | Per wavelength |
| Ledger and hit weights | `hero.rs:1414` | Per wavelength |

After a split, everything is per wavelength, the search included
(`hero.rs:1279`).

### What this says about "time grows with N"

In the flat-index cascade the searches and interactions do not change with N.
Only per-wavelength work grows: 12 evaluations and 8 coating calls per
wavelength per bundle. The growth there cannot come from geometry.

A `NavetteCoating` call is a solve unless its cache holds the exact wavelength
and angle (`coating.rs:485`–`515`). A sampled source gives every bundle its own
values, so it should nearly always solve. The hit rate was not counted. Every
call also takes the cache lock twice on a miss, and all threads share that lock.

The counts do not say what one solve costs against one search. That needs the
profile in section 6.

### Possible changes, ranked by the share of counted work removed

| Change | Removes, as counted | Bit-identical |
|---|---|---|
| 1. Solve a whole bundle's N wavelengths in one `solve_grid` call (`coating.rs:226`). Needs a batched method on `Coating`. | Mirror coating calls from `4N` to 4 per bundle: 75 % at N = 4, 87.5 % at N = 8. The solved points stay `4N`, so the gain per point is unknown. | Expected, not proven. It needs a test against single solves. |
| 2. Use `CoatingLut` for the mirrors. No code change. | All `4N` solves per bundle, replaced by `4N` lookups. | No. It interpolates. |
| 3. Skip media and interaction at absorbing surfaces, such as the detector. | 4 of 12 interactions, so 33 % of evaluations in the cascade. No coating calls. | Yes. An invalid index at an absorber would no longer be reported. |
| 4. Set the coating cache to 0 for sampled sources (`with_cache_capacity(0)`). No code change. | The lookup, two locks and the insert of each missed mirror call. No solves. | Yes. |
| 5. Search once for split children, as a packet. | At most the extra searches: 28 of 41 at N = 8 in N-BK7, 123 of 146 in the prism. A packet shares only part of them, because the paths diverge. | Possible, with care. A large change. |
| 6. `DispersionPolicy::Terminate` for flux runs. Existing setting. | The split children and their searches. | No. A different estimator with more variance in colour. |

Change 3 removes the most certain work for the least code. Change 1 matters most
if the profile shows the solve dominating.

## 6. For the timing session

Nothing here was timed or profiled. On a quiet machine:

```bash
python scripts/f7-bench.py hero
```

For where the time goes, run the one bench under a sampling profiler. Build the
test binary with symbols, then start it under the profiler:

```bash
CARGO_PROFILE_RELEASE_DEBUG=true cargo test --release -p taffeta-waveguide --test hero --no-run
# then, with the binary path that command prints (samply shown):
samply record <binary> --ignored --exact f7_hero_n_on_a_waveguide --nocapture --test-threads 1
```

Read the self time of the navette solve, the cache functions of
`NavetteCoating`, `nearest_avoiding` and `trace_one_hero`. Set
`RAYON_NUM_THREADS=1` once as well, to see the share of the shared cache lock.

## 7. Left out

- No optimisation was made.
- `aiming.rs` needs no change.

## 8. Files outside the owned ones

- `crates/taffeta-waveguide/src/cv.rs`: uses the new cutoff level.
- `crates/taffeta-waveguide/src/lib.rs`: re-exports `CutoffReference`.
- `docs/hero-wavelengths-report.md`: one bullet on the cutoff.

## 9. Proposed amendments

`docs/followup-plan-0.2.x.md`, "Energy cutoff on hero traces":

> Done. `TraceConfig::with_relative_cutoff` measures the cutoff against the
> launch weight, per wavelength. The default stays absolute. The effect on wide
> bundles is documented. A per-wavelength ledger defect of `Split` traces was
> fixed with it. See `docs/hero-cutoff-and-width-report.md`.

`docs/followup-plan-0.2.x.md`, "Hero width, open":

> Counted. While whole, a bundle shares its searches and repeats media,
> interaction and coating work per wavelength. After a split it shares nothing.
> A timing profile is still needed before a change. Candidates are ranked in
> `docs/hero-cutoff-and-width-report.md`.

`crates/taffeta-py/CHANGELOG.md`:

> - Added `TraceConfig.with_relative_cutoff()` and `TraceConfig.cutoff_reference`.
> - Fixed: hero traces with split dispersion booked companion wavelengths' ledger
>   values in the first slot.

`docs/results.md`:

> With an absolute cutoff of 1e-6 the N-BK7 cascade drops 0 %, 0.9 % and 14 % of
> the input at N = 1, 4 and 8. With a relative cutoff of 0.1 it drops 5.8 %,
> 5.7 % and 5.7 %.
