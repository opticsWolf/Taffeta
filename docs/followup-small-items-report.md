# Small corrections and missing checks, items F5a to F5e

Branch `opticsWolf/w1-small-items`, cut from `dev` at `8405a854`.
Plan: [followup-plan-0.2.x](followup-plan-0.2.x.md). Date: 2026-12-24.

## a. Shared random seed

### The overlap, before the fix

`crates/taffeta-waveguide/tests/seed_streams.rs` draws five numbers for each of
4096 source points and compares them with the roulette stream of the same ray.
It tries the seeds 0, 1, `0x5EED_0001`, `u64::MAX` and their four guide-pilot
seeds. Before the fix it failed for all eight seeds with the same counts:

```text
seed 0x...: 20480 of 20480 numbers equal the same ray's roulette draw,
20480 equal some roulette draw
```

For seed 0, ray 0, both streams gave
`0.1097431564545912, 0.7912226284635486, 0.44920956622724173,
0.5219074163374714, 0.3960637010843786`.

One case needed no mistake by the user. `trace_to_target_sampled` drew the pilot
source batch with `pilot_seed`, and the pilot roulette traced ray `i` with
`stream_seed(pilot_seed, i)`. So inside one guided sampled run, source point `i`
and the roulette of pilot ray `i` used the same numbers.

### The fix

`Sequence::Pseudo.fill_point` now seeds point `i` with
`stream_seed(scramble_seed ^ PSEUDO_POINT_DOMAIN, i)`. After the change the test
finds no shared number.

`Sequence::Pseudo.iter` is left unsalted. It is one sequential stream from
`Rng::new(scramble_seed)`. It equals the stream of a single-ray trace given that
same seed, but no batch trace stream, because batch streams are all
`stream_seed(..)` values. Its callers in the crates are the sequential sampled
MTF, which has no roulette, and tests. A salt would move the Python-visible MTF
numbers for no batch benefit. The doc comment now says not to pass one seed to
both `iter` and a single-ray trace.

`Sequence::Sobol` and roulette are bit-identical. The values in
`sobol_points_and_roulette_streams_are_unchanged` were recorded before the
change and pass after it: digests of 32-dimensional Sobol points, of the
roulette streams and of `iter`, plus two literal values of each.

### Audit of `stream_seed` and `Rng::new`

"Safe" means: with one user seed, no other stream in the same kind of run gets
the same numbers.

| Place | Purpose | Seed and salt | Safe |
|---|---|---|---|
| `taffeta-core` `sequence.rs`, `Pseudo.fill_point` | source and trial points | `stream_seed(seed ^ PSEUDO_POINT_DOMAIN, i)` | **was not**; fixed |
| `sequence.rs`, `Pseudo.iter` | sequential point stream | `Rng::new(seed)`, none | safe against batches; equals a single-ray trace with the same seed |
| `sobol.rs`, `dimension_seed` | Owen scramble per dimension | `stream_seed(seed, d) >> 32`, none | safe: same value as ray `d`'s roulette seed, but cut to 32 bits and used as a scramble key; no number is reused |
| `trace.rs` / `cv.rs`, batch traces | roulette of ray `i` | `stream_seed(config.seed, i)` | safe now |
| `trace.rs` / `cv.rs` / `hero.rs`, single ray | roulette | `Rng::new(seed)`, caller's seed | safe (caller chooses) |
| split copies | child streams | `split_seed` with its own constants | safe |
| `trace.rs` `train_guide` | pilot roulette | `stream_seed(stream_seed(config.seed, u64::MAX), i)` | safe |
| `trace.rs` `trace_to_target_sampled` | pilot source batch | the same `pilot_seed`, to `fill_point` | **was not** (above); safe now |
| `trace.rs`, sampled loops | source batch `b` | `stream_seed(config.seed, b)`, none in the tracer | safe now: `fill_point` salts it |
| `trace.rs`, sampled loops | trace batch `b` | `stream_seed(config.seed ^ 0xA5A5_5A5A_D3C3_B2A1, b)` | safe |
| `trace.rs` / `cv.rs`, `trace_to_target` | trace batch `b` | `stream_seed(config.seed, b)`, none | safe inside a run; see below |
| `cv.rs`, pilot and sampled loops | source and trace | `PILOT` and `TRACE` domains | safe |
| `hero.rs`, `hero_seed_for` | roulette of ray `i` | mix of `base + i * 0x9E37_79B9_7F4A_7C15` | **not safe for some seed pairs** |
| `hero.rs`, split samples | child streams | `Rng::new(hero_seed_for(child draw, s))` | safe |
| `hero.rs`, polarized-unpolarized | two input states | same seed on purpose | intended |
| `tolerance/monte_carlo.rs` | trials | `mix(seed ^ mix(batch))`, then Sobol or `Pseudo` with one more `mix` | safe |
| `metric.rs`, pupil points; MTF scrambles | fixed pattern, not a sample of chance | own seeds | safe |

`config.seed` is used without a salt for one kind of source seed:
`stream_seed(config.seed, b)` in the sampled loops. It is the same value as the
trace batch seed of a separate fixed-bundle run. Before the fix, the source
points of a sampled run could equal the roulette numbers of that other run. With
the salt in `fill_point` they cannot.

Remaining findings, not fixed:

1. **Hero streams shift.** With `G = 0x9E37_79B9_7F4A_7C15`, ray `i` of base
   seed `s` has the same stream as ray `i - 1` of base seed `s + G`. No caller
   in the repository uses such a pair. Proposal: derive hero seeds with
   `Rng::stream_seed(base, i)`. This moves hero roulette numbers, so it needs its
   own change. The comment that says it matches `trace.rs` is also out of date.
2. **`iter` and a single-ray trace.** Proposal: keep the documented rule.
3. **A deliberate seed.** A source seeded `s` still equals roulette seeded
   `s ^ PSEUDO_POINT_DOMAIN`. A salt cannot remove this, and nobody hits it by
   chance.
4. `docs/l4-differentials-report.md` line 115 warns that one seed for a `Pseudo`
   source and roulette correlates the draws. That no longer holds. Proposal: add
   a short note there.

### Statistical tests

No test failed after the change, so no 32-seed check was needed.
`cargo test --workspace --no-fail-fast` gave 1475 passed, 0 failed, 89 ignored.

### Numbers that move

For a given seed, every figure built on pseudo-random points moves. That is the
tolerance Monte Carlo past 32 dimensions, and the waveguide's `Pseudo` source
benches. Old values are from binaries built without the salt, new values from
binaries built with it, on the same tree. No document was edited for this.

No sensitivity, ranking, nominal value, `Sobol` value below 33 dimensions or
RSS value moved.

#### `docs/t2-t4-tolerancing-report.md`

| Section | Quantity | Old | New |
|---|---|---|---|
| 4 | axial spot µm, 50 / 90 / 98 | 23.45 [23.22, 23.71] / 31.80 [31.48, 32.08] / 36.19 [35.79, 36.87] | 23.45 [23.22, 23.71] / 31.80 [31.49, 32.08] / 36.19 [35.79, 36.88] |
| 4 | 5° spot µm, 50 / 90 / 98 | 24.31 [24.10, 24.53] / 32.71 [32.37, 33.04] / 37.31 [36.76, 37.81] | 24.30 [24.09, 24.54] / 32.71 [32.36, 33.03] / 37.31 [36.77, 37.82] |
| 5 | RSS table, Monte Carlo at 10 % | 0.646747 ± 0.001774 | 0.646743 ± 0.001773 |
| 5 | RSS table, Monte Carlo at 100 % | 0.647831 ± 0.017684 | 0.647794 ± 0.017676 |
| 5 | yield, none | 0.007, 90th percentile at 5° 0.917 | 0.007, 0.918 |
| 5 | yield, best axial wavefront | 0.780 [0.767, 0.792], 90th at 5° 0.263 | 0.778 [0.765, 0.790], 0.264 |
| 5 | standard error of that yield | 0.0027 | 0.0044 |
| 5 | variance ratios, 15 dimensions, 128 / 256 / 512 | 4.12 / 3.13 / 3.81 | 3.11 / 2.69 / 3.13 |
| 5 | variance ratios, 27 dimensions | 1.8 / 1.9 / 2.3 | 1.4 / 2.3 / 3.2 |
| 5 | variance ratios, 39 dimensions | 2.0 / 3.3 / 3.6 | 2.7 / 3.2 / 5.1 |
| 5 | prose: pseudo spread at 256 and 512 trials, 15 dimensions | 0.001462, 0.001017 | 0.001356, 0.000922 |
| 8 | Cooke yield, 256 trials | 0.738 [0.681, 0.788] | 0.730 [0.673, 0.781] |
| 8 | Monte Carlo spread against RSS at 10 %, 512 trials | 1.2 % | 1.6 % |

The twofold trial-count result at 15 dimensions still holds: 128 Sobol trials
(0.001121) beat 256 pseudo-random ones (0.001356), and 256 (0.000827) beat 512
(0.000922). At 27 dimensions and 128 trials the ratio is now below 2.

#### `docs/results.md`

| Place | Old | New |
|---|---|---|
| 5.31, Cooke yield, 256 trials | 0.738 [0.681, 0.788] | 0.730 [0.673, 0.781] |
| 5.31, yield, 4096 trials | 0.780 [0.767, 0.792], s.e. 0.0027 | 0.778 [0.765, 0.790], s.e. 0.0044 |
| 5.31 and section 6, variance ratios at 27 and 39 dimensions | 1.8 to 3.6 | 1.4 to 5.1 |
| 5.31, Monte Carlo spread against RSS at 10 % | 1.2 % | 1.6 % |
| section 6, T1 to T5 row: yield | 78.0 % (76.7 to 79.2 %) | 77.8 % (76.5 to 79.0 %) |
| section 6, 10 % spread against RSS | within 0.4 % | within 0.5 % |
| 5.18 and nearby rows, D65 `Pseudo` | see the hero table below | |

#### `docs/implementation-0.2.0-worker-followups.md`

Variance ratios 1.8 to 3.6 become 1.4 to 5.1. The yield 78.0 % (76.7 to 79.2 %)
becomes 77.8 % (76.5 to 79.0 %).

#### `docs/form-power-normal-report.md`

| Seed, rule | Old yield | New yield |
|---|---|---|
| 1, parabolic | 0.7767 ± 0.0023 | 0.7755 ± 0.0037 |
| 1, normal | 0.7826 ± 0.0017 | 0.7789 ± 0.0030 |
| 2, parabolic | 0.7710 ± 0.0042 | 0.7693 ± 0.0039 |
| 2, normal | 0.7729 ± 0.0029 | 0.7753 ± 0.0048 |

Its conclusion, the same yield within the sampling error, still holds.

#### `crates/taffeta/examples/tolerancing.rs`

It prints the tables above. The source has no expected numbers to change. Both
modes were run before and after.

#### `docs/hero-wavelengths-report.md`, section 3

`bench_d65_sample_ratio`. The `Sobol` columns are unchanged.

| N | Hero4+Prod old / new | Single1+Prod old / new | Single1+Unif old / new |
|---:|---|---|---|
| 64 | 7.02e-3 / 7.91e-3 | 4.58e-2 / 4.94e-2 | 6.62e-2 / 6.96e-2 |
| 256 | 3.72e-3 / 3.20e-3 | 2.33e-2 / 2.21e-2 | 3.27e-2 / 3.05e-2 |
| 1024 | 1.93e-3 / 1.79e-3 | 1.24e-2 / 1.16e-2 | 1.79e-2 / 1.67e-2 |
| 4096 | 9.71e-4 / 8.50e-4 | 5.62e-3 / 5.70e-3 | 8.04e-3 / 8.55e-3 |
| 16384 | 4.25e-4 / 4.35e-4 | 2.68e-3 / 2.96e-3 | 4.05e-3 / 3.97e-3 |
| 65536 | 2.40e-4 / 2.23e-4 | 1.33e-3 / 1.39e-3 | 1.84e-3 / 1.90e-3 |

The extrapolated sample counts for 1e-4 move from about 3.8e5, 1.16e7 and
2.23e7 to about 3.3e5, 1.27e7 and 2.37e7. So "about 31x" becomes about 39x and
"about 59x" becomes about 73x. These ratios rest on one point each and are this
sensitive to the seed set. The same figures are quoted in `results.md`.

#### Waveguide benches with `Pseudo` sources

| Document and quantity | Old | New |
|---|---|---|
| `colour-eyebox-report.md` and `results.md` 5.19: 95 % CI coverage, X / Y / Z / u′ / v′ / ΔE00, % | 93.41 / 93.50 / 93.41 / 93.75 / 94.78 / 94.56 | 95.78 / 95.47 / 95.56 / 95.59 / 93.81 / 94.53 |
| `l4-differentials-report.md`: curved plate, interior cell coverage | 1034/1100 (94.0 %) | 661/700 (94.4 %) |
| same bench: sample cell reference | 0.097795 | 0.097536 |
| same file, H2 polarized: 10⁷-ray energy, coverage | 0.682997, 26/30 | 0.682994, 27/30 |
| `results.md` 4.x and 5.x, L3 coverage (z = 1.96 / t) | 94.92 % / 95.31 % | 94.44 % / 94.62 % (floor 94.09 %) |
| `results.md`, sampled source unbiasedness, `Pseudo` | 0.88 SE (as documented) | 1.15 SE |
| `results.md`, B1 2-D facets, 0.5 %, batch 256: `Pseudo` rays (ratio) | 2816 (2.75x) | 3072 (3.00x) |
| M2 256-seed unbiasedness: 10⁷-ray reference `min/max`, 9-point | 0.000210, 0.132630 | 0.000208, 0.132442 |

The B1 2-D table at 1 % and batch 64 gives 704 `Pseudo` against 384 `Sobol` rays
(1.83x) both before and after. `results.md` says 768 against 320 (2.4x). So that
row was already out of date before this change. Proposal: re-bench it with item
d.

Every limit in these benches still holds after the change. The sampled-source
"Old" value is the documented one; it was not rerun without the salt.

Not rerun, because they take more than ten minutes: `k3_b1_table` (40 facets,
`results.md`: 20 992 `Pseudo` against 1 024 `Sobol` rays, 20.5x; also quoted in
`plan-2026-12.md`) and `k3_uniformity_calibration_sweep` (calibration ranges in
`results.md`). These benches print tables and assert no statistical limit. Their
documented figures may move. Both ran on 2026-12-25: 18,944 against 1,024 rays,
18.5x, and a calibration within 0.857–1.159 ([F7 report](f7-measurements-report.md)).

The roof-prism bench rays also use `Pseudo` points. Those benches report
wall-clock times, which were not rerun.

#### Python

`pytest crates/taffeta-py/tests` with a release extension: 140 passed. This
includes the sampled eyebox limit with a `Pseudo` sequence.

### Changelog

One entry under 0.2.1, "Fixed", in `crates/taffeta-py/CHANGELOG.md`.

## b. Absorbing sensor

New file `crates/taffeta-waveguide/tests/sensor_absorbing.rs`. The expected
values come from complex Fresnel equations written in the test. The test checks
its own formulas with `R + T = 1` to 1e-14.

It covers indices `4.15 + 0.044i` and `0.6 + 3i`, 0 to 80 degrees in steps of 5,
two azimuths, both sides, and s, p, 45-degree linear, circular and elliptic
states. It compares reflected, admitted, projected-away and recorded power, the
complex in-plane field, its Stokes vector and the ledger, all to 1e-12.

Both tests pass. The sensor code needs no change.

| Index | Worst power error | Worst field error | Worst ledger error |
|---|---|---|---|
| `4.15 + 0.044i` | 1.07e-15 | 5.55e-16 | 4.44e-16 |
| `0.6 + 3i` | 6.66e-16 | 2.78e-16 | 4.44e-16 |

## c. Hero report

- `hero-wavelengths-report.md`: the validation row and the section 7 item are
  marked as replaced by C1, with a link. The old text is still readable.
- `l4-differentials-report.md` does not describe the refusal. The word "hero"
  does not appear in it, and its "refuse" lines are about invalid
  differentials after a direction change.
- The two sentences that said it did are corrected, in `c1-coverage-report.md`
  and `implementation-0.2.0-worker-followups.md`.

## d. Facet-array timings

The sections are sections 17.4 to 17.9 of
`crates/taffeta-waveguide/docs/milestone-2-report.md`. The coupler media order
was wrong from `d1f754b` (2026-12-11) to `bd4f01d` (2026-12-17).

No wall-clock number of these sections was measured again on the corrected
launch, except the throughputs of 17.8, which are not facet-array numbers. J3,
K1 and M3 timed the 40-facet and 2-D arrays again later, but all before the fix.

"Marked" below means marked in the milestone report. Its note at the top of
section 17 names 17.3, 17.4, 17.5 and 17.9. `coating-side-report.md` section 10
says "17.4 to 17.9 ... flagged there", which is wider than the note.

| Where | Numbers | Status | Proposal |
|---|---|---|---|
| 17.4 rows | deterministic 14.67 ms; plain draw 0.095 ms a batch, 415.9 ms; eyebox-aware 0.333 ms a batch, 5.2 ms | marked old; timed again later (J3, K1, M3), still pre-fix | keep; re-bench in one quiet session |
| 17.4 targets | 5.2 against 14.7 ms (0.36, 2.8x); 80x against the plain draw | marked old; the 5.2 ms is already withdrawn by 17.9 | keep as history |
| 17.5 sweep, 10 to 30 facets | 0.18 / 1.0, 0.30 / 14.9, 7.65 / 7.9 ms; crossover N = 30 | marked old; not measured again | re-bench, or label "pre-fix, not repeated" in `results.md` wherever quoted |
| 17.5, 40 facets and 2-D | 14.16 / 4.9 ms; 56.20 / 224 ms | marked old; timed again later (K1: 22.43 and 169.33 ms; M3: 14.0 and 1.6 ms), all pre-fix, other settings | re-bench with 17.4 |
| 17.6 | τ = 1.04 µs; t_batch = 0.333 ms; 92.8 ms; ratios 2.88 and 0.056 | neither: derived from 17.3 to 17.5, not named in the note | add 17.6 to the note |
| 17.7 | 875 ms against 5.2 ms (168x) | neither | add 17.7 to the note |
| 17.8 | 3.81 to 3.87 M rays/s; 694 to 749 k rays/s | measured again later (`results.md`, Phase H: 3.73 to 3.84 M and 706 to 750 k) | none |
| 17.8 | expansion fixture 3.06 M rays/s | neither; not a facet-array number | none |
| 17.9 table | fixed 5.11; 1e-6 6.19; 1e-7 14.78; 1 % adaptive 26.13; 0.5 % 99.3 ms; 22 to 28 ms; 0.47 against 0.32 ms a batch | marked old; the 26.1 ms is quoted on in J3 and `results.md`; not measured after the fix | re-bench; until then mark the quotes in `results.md` as pre-fix |

`results.md` quotes 14.8, 26.1, 13.4, 22.43 and 169.33 ms in several places. Its
note after the K-rows marks only the tree-size row as pre-fix. Its item 39 marks
row 31, 5.3 and 5.11. Rows 43 and the "which method" table (5.29) are not marked.

## e. G2 verdict

Proposed sentence for the row in `results.md` section 6:

> G2's 10x target is charged against the deterministic run at the coarsest
> cutoff whose map is within 1 % RMS of the converged map (`1e-7`, 73.7 ms), so
> the verdict is **missed by 7x** (the draw is 1.4x faster).

Reason: the draw stops at 1 % RMS. Both sides must pay for the same error, and
the owner's targets speak of 1 % RMS. The `1e-7` map is 0.698 % from the
converged one. The `2e-9` row is converged to 0.029 %, so it buys about 24 times
less error than the draw. Its 2.6x can stay as a note for studies that need a
converged map. It is not the verdict.

This is the rule the workstream set ("choose the deterministic cutoff that just
reaches 1 %"). Milestone report sections 16.6 and 17.6 and the plan table
already use it.

Both times are from the pre-H2 G2 fixture as measured then. They were not
measured again here.

## Proposed amendments, not applied

1. `results.md` section 6, G2 row: the sentence in item e.
2. `results.md` and the reports listed in item a: update the moved figures, or
   date them as measured before the source-seed salt.
3. `l4-differentials-report.md`: note that a shared seed no longer correlates a
   `Pseudo` source with roulette.
4. `milestone-2-report.md`: add 17.6 and 17.7 to the pre-fix note (item d).
5. A follow-up item: derive hero ray seeds with `Rng::stream_seed` (item a).
6. A follow-up item: one quiet session to re-bench the facet-array timings.

## Gate

| Command | Result |
|---|---|
| `cargo fmt --all --check` | clean |
| `cargo clippy --workspace --all-targets -- -D warnings` | clean |
| `cargo test --workspace --no-fail-fast` | 1477 passed, 0 failed, 89 ignored |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | clean |
| `cargo check -p taffeta-py` | clean |
| `pytest crates/taffeta-py/tests` | 140 passed |

The viewer was not checked: no public API changed. `mypy` was not run: no Python
source or stub changed. The wall-clock columns of the reruns were taken on a
loaded machine and are not quoted as timings.
