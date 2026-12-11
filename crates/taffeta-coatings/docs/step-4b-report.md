# Step 4b, part 1 — a phase-accurate coating table

What changed, in one list:

- the angle axis is blended in the **signed exit cosine**, not in `cos θ`;
- the reflection channels are blended **log-polar** in the total-internal-reflection
  segment;
- refinement is **per cell** and driven by **two gates** (modulus and phase);
- `taffeta_core::Coating` gained `amplitudes` and `try_response`, implemented by
  the exact and tabulated coatings;
- the build-time error measure reports **three** numbers and skips (and counts)
  what it cannot measure.

## 1. The Bragg mirror's `max_error` of `1.2e2`

It was not a mis-scaled ratio and not a resonance. It was **an absolute error norm
over a coefficient that is not an amplitude at all**, in the one place where that
coefficient is unbounded.

navette reports `t_p` as the **tangential**-field ratio, `cosθ₂/cosθ₁` times the field
one (`NavetteCoating::amplitudes`, pinned by the test
`navette_p_amplitude_is_the_tangential_field_coefficient`). On the back side of the
test mirror (glass 1.52 → air 1.0) the exit wave is evanescent over `cos θ < 0.7531`,
`cosθ₂ = iκ`, so that ratio carries a `1/cosθ₁` and grows without bound towards
grazing. Measured at 420 nm on the back side of the 12-layer mirror:

| cos θ | 0.0 | 2.4e-4 | 2.0e-3 | 1.6e-2 | 5.0e-2 | 0.2 |
|---|---|---|---|---|---|---|
| `|t_p|` | **1.27e2** | 1.27e2 | 1.23e2 | 58.0 | 17.9 | 2.49 |
| `|t_s|` | 0 | 1.2e-5 | 9.4e-5 | 7.5e-4 | 2.4e-3 | 7.1e-3 |
| `R`, `T` | 1, 0 | 1, 0 | 1, 0 | 1, 0 | 1, 0 | 1, 0 |

Nothing is transmitted there (`T = 0` to the solver's rounding) and the Jones door
returns its zero limit, so no tracer reads that number; but the old measure took the
complex norm of all four channels at every cell midpoint, so the delta of a `1.3e2`
coefficient across the first cell (width 1/64 of the angle range) came out at
`1.2e2` and was reported as the table's accuracy. The four test stacks on a
64-interval grid were `1.40e-2` (AR), `1.20e2` (Bragg), `1.66` (partial mirror),
`6.10e-2` (metal) for the same reason in decreasing measure — the last two are the
same channel where the stack is less reflective.

**The fix**, in three parts:

- the measure compares **moduli**: `||a| − |a|̂|| / max(|a|̂, 1)` — absolute for an
  amplitude a propagating wave can carry, relative above it, so a coefficient that
  cannot be an amplitude no longer sets the number;
- the **transmission channels are skipped above an evanescent exit**, and the skip is
  counted (`evanescent_transmissions_skipped`, 86 400 channels on the default grid);
- the **phase is a separate number** (`max_phase_error`, radians), so a phase that
  turns over inside a cell is reported as such instead of as an amplitude error.

What is left for the Bragg mirror on the default grid is real: the first cell from
grazing, where `r_p` passes through zero and its phase turns over inside one cell
(cos = 0.0078, modulus error 3.0e-1; 328 of 305 999 reflection samples are more than
0.1 rad out, i.e. 0.1 %). Everything from the second cell on is `2.3e-2` or better.

## 2. Error numbers, before and after

Default grid, all four test stacks: `angle_intervals(64)` over `cos θ ∈ [0, 1]`
(256 nodes with the graded band around the critical angle) × 301 wavelengths
(400–700 nm, 1 nm).

Before = `max_error()` of the old code: the complex norm of `rs, rp, ts, tp`, all
cells, all channels. After = the new `max_error()` (modulus, transmission skipped in
the evanescent segment) plus the two new numbers. The definition changed, so the two
`max_error` columns are not the same quantity; the like-for-like comparison is in the
next table.

| stack | before | after: amplitude | phase (rad) | power |
|---|---|---|---|---|
| quarter-wave AR | 1.40e-2 | 1.56e-2 | 2.34e-2 | 3.12e-2 |
| 12-layer Bragg mirror | **1.20e2** | **2.99e-1** | 3.11 | 5.09e-1 |
| partial mirror | 1.66e0 | 2.23e-2 | 2.84e-1 | 4.53e-2 |
| absorbing metal layer | 6.10e-2 | 7.59e-2 | 7.69e-2 | 1.49e-1 |

Cells next to the critical angle — like for like, the old measure's own basis
(complex distance to the exact solve at the cell midpoint), `MgF2` AR stack,
32 intervals, 500–520 nm at 2 nm steps, same two cells in both runs:

| cell | width in cos θ | before | after: amplitude | after: phase |
|---|---|---|---|---|
| below the critical angle | 8.2e-5 | 1.40e-2 | **1.17e-12** | **7.28e-5 rad** |
| above the critical angle | 2.7e-5 | 8.02e-3 | **1.40e-4** | **3.66e-5 rad** |

Target-driven builds, `.target_error(1e-4)` on `cos θ ∈ [0.15, 1]` (32 intervals) ×
540–560 nm at 2 nm:

| stack | before (global halving) | after (per cell) |
|---|---|---|
| quarter-wave AR | 129×41 nodes, 2 rounds, 9.22e-5 | 84×21 nodes, 2 rounds, 9.92e-5 |
| 12-layer Bragg mirror | 513×161 nodes, 4 rounds, 2.52e-5 | 255×81 nodes, 3 rounds, 9.05e-5 |
| partial mirror | 129×41 nodes, 2 rounds, 6.67e-5 | 129×41 nodes, 2 rounds, 6.64e-5 |
| absorbing metal layer | 257×81 nodes, 3 rounds, 6.85e-5 | 88×21 nodes, 3 rounds, 9.47e-5 |

The Bragg mirror reaches the same target with half the nodes in each axis, and the
metal layer with a third of the angle nodes and a fifth of the wavelengths, because
only the cells that miss a gate are refined.

## 3. Timings

Release build, `cargo test -p taffeta-coatings --release -- --ignored --nocapture`,
448×301 nodes (64 uniform intervals plus the graded band), 400–700 nm at 1 nm:

```text
build: 141.6 ms for 448x301 nodes (134848 nodes/side), measured error 8.26e-2
lookup: 130.4 ns per response, exact navette 10775.9 ns, 83x faster
```

So `130 ns` against `10.8 µs` (was `~100 ns` against `11.1 µs`): the blend
coordinate costs one square root and one division per axis endpoint, about 30 ns on
a `response`. The build is two navette solves per side per round (one over the
nodes, one over the midpoints) — unchanged in structure, and now it stops earlier
because a round only adds the nodes the gates asked for.

**Baseline, 2026-12-11 (commit `d0fc83c`).** Three runs of the same test on a
quiet machine, with the full workspace suite in release:

```text
lookup: 297.5 ns per response, exact navette 15602.4 ns, 52x faster
lookup: 190.9 ns per response, exact navette 11136.6 ns, 58x faster
lookup: 224.1 ns per response, exact navette 11041.2 ns, 49x faster
```

That is 190–300 ns per lookup, against the 130 ns above, while the exact solve is
unchanged at 11 µs (15.6 µs in the first run). **Answered in §7.2**: the gap was
the machine, not the code. `9e8af25` and `0963484` carry the same `lut.rs` and the
same test, and in one quiet window today they measure 150–183 ns each. §7 then
profiles the lookup and takes it to a median of `105.7 ns` on this machine.

## 4. The rest of the changes

- **`blend_coordinate`** (private): the signed exit cosine
  `v = sign(1 − s²)·√|1 − s²|`, `s = n₁sinθ₁/n₂`, so `v = Re cosθ₂` in the
  propagating segment and `v = −Im cosθ₂` in the TIR segment. Monotone and
  continuous through the critical angle, and linear in the square root on both
  sides, which is the shape the amplitudes and phases actually have. Evaluated with
  the query's own media, so **the split follows the critical angle of every
  wavelength** rather than a fixed node — a dispersive medium needs nothing else.
  Absorbing media have no critical angle and use the plain cosine.
- **Log-polar blend**: in the evanescent segment the two reflection channels are
  blended as `ln|a|` and an unwrapped phase (`lift_phase`, the phases lifted into one
  branch so a blend never crosses a cut). The guard is
  `LOG_POLAR_MIN_MODULUS = 0.5`: every corner of the cell must clear it, because
  `ln|a|` is the wrong coordinate where `|a|` spans decades (the geometric mean of
  `1e-3` and `1` is `3e-2`, the linear mean `0.5`). The transmission channels are
  never blended log-polar.
- **Per-cell refinement**: `measure` records which cells missed a gate and by how
  much; `build` inserts the failing cells' midpoints, along the axis the failure
  runs in — a failure that repeats across the wavelengths of one `cos θ` cell is
  angular and gets an angle node, one that repeats across the angles of one
  wavelength is spectral and gets a wavelength node, and a table that fails in more
  than half its cells is simply too coarse and gets both. `max_nodes` bounds the
  result; `MAX_REFINEMENT_ROUNDS = 8` bounds the rounds.
- **Gates**: `target_error` (modulus) and the new `target_phase_error` (radians);
  `target_met` covers both. The phase gate only judges the reflection channels, and
  only where `|r| ≥ PHASE_MIN_MODULUS = 1e-3` — the phase of a vanishing coefficient
  has no content.
- **Stats**: `max_error`, `max_phase_error`, `max_power_error`,
  `evanescent_transmissions_skipped`, `target_phase_error`, plus the existing
  `nodes`, `refinements`, `target_met`, `fallbacks`.
- **`taffeta_core::Coating`** (additive, defaulted, all existing implementors compile
  unchanged):
  - `fn amplitudes(..) -> Option<Amplitudes>` — default `None`; `FresnelCoating`
    returns `fresnel::amplitudes`, `IdealCoating` stays `None`;
  - `fn try_response(..) -> Result<Power, CoatingError>` — default wraps `response`;
  - `taffeta_core::coating::CoatingError` is the new coarse error type
    (`OutOfRange`, `SolveFailed`), and `taffeta_coatings::CoatingError` maps into it.
  - `NavetteCoating` and `CoatingLut` implement both: a refused solve is an `Err` and
    an out-of-table query is an `Err`, while `response` keeps its always-answer
    contract and its fallback counter. Both `amplitudes` doors answer in the **field**
    normalization of `fresnel::Amplitudes` (the tangential `t_p` carried to the field
    one by the new `polarization::field_amplitudes`, which
    `JonesMatrix::from_coating_amplitudes` now shares).
- **Tests** (`lut_tests.rs`, plus unit tests in `lut.rs` and `coating.rs`):
  the two cells next to the critical angle meet a `5e-4` amplitude and `5e-4 rad`
  phase gate; a phase target is its own gate and is met; the TIR phase tracks the
  exact solve over the whole segment (`< 5e-3 rad`, modulus exact to `1e-15`); every
  lookup is finite at `cos θ = 0`, at the exact critical angle and at ±1e-9/±1e-6/
  ±1e-3 around it; the reported numbers equal an independent sweep of every cell
  midpoint (including the skipped transmissions); the Bragg mirror's number is
  meaningful and its worst cell located; the trait defaults and overrides behave.

## 5. What is still a limit

- The **first cell from grazing** is where every stack is worst, because what it
  contains is the zero of `r_p` — a multilayer's p-reflectance minimum sits below
  `cos θ ≈ 0.05` and the phase turns over by π across it. **Graded since §7.5**
  (`CoatingLutBuilder::grazing_nodes`, on by default at 32 nodes): the amplitude
  and power errors of that cell drop by a factor of eight to sixteen, and a
  `1e-2 rad` phase gate becomes reachable. A `1e-3 rad` one does not: §7.5
  derives the cell width it would need (`h ≤ √(8ε·PHASE_MIN_MODULUS/|r''|)`,
  about `1e-5` in `cos θ`) and the builder reports `target_met() == false` with
  the achieved number instead of claiming otherwise.
- A **phase target of `1e-3 rad` at `cos θ = 0`** on a mirror stays out of reach,
  and now for a reason that is derived rather than observed: see §7.5. Refinement
  gets the mirror to `2.51e-3 rad` on 533×444 nodes and stops there.
- The transmission channels above an evanescent exit are stored and interpolated but
  **not measured**: navette's tangential `t_p` is unbounded there and nothing
  transmits. The count is on the table.

## 6. Verification

```text
cargo test -p taffeta-core -p taffeta-coatings -p taffeta-seq -p taffeta-waveguide -p taffeta-materials -p taffeta-io
                                            -> 48 test binaries, 0 failures
cargo clippy -p taffeta-core -p taffeta-coatings --all-targets -> clean
cargo clippy --workspace --all-targets -> only the pre-existing manifest warnings
cargo doc --workspace --no-deps -> no new warnings (the `to_navette` one in
                                   stack.rs predates this change)
```

At the moment this was finished, `crates/taffeta` (the umbrella crate, another
worker's file — not touched here) was mid-edit: its `tests/import.rs` fixtures were
failing, so a whole-workspace `cargo test` was red on that crate alone. Everything
this task touched is green.

## 7. Performance pass, 2026-12-12

Measured against `0963484` (this file's code) and `9e8af25` (the commit whose
`130.4 ns` is quoted in §3), both in release, both with the stages and the
throughput test below. The machine is the same one as §3 and it is **shared with
four other workers**: everything here was taken in a window where no `rustc`
was running, and every stage number is the best of three passes over 200 000
random queries (a stage benchmark reuses its queries, so it is L3-warm; the
throughput test, one cold pass, is the number that counts).

### 7.1 Where the time went

The lookup was never solver-bound. Stage costs, ns per call:

| stage | before (`0963484`) | after | what it is |
|---|---|---|---|
| axis searches, both | 24.9 | 12.6 | cos θ search + wavelength search |
| … the cos θ search | 15.6 | 7.4 | down 448 graded nodes, then 464 |
| … the wavelength search | 6.8 | 5.0 | uniform, one divide |
| one blend coordinate | 8.9 | 8.4 | one square root and one division |
| `locate` + `place` | 78.9 | 39.2 | the cell and its fraction |
| the whole cell | 74.0 | 40.4 | + the ambient-media gate |
| + the power blend | 121.5 | 113.0 | + four corners of `R`, `A` |
| `lookup` (returns a `Power`) | 143.7 | 70.9 | the public door |
| `response` (the trait door) | 136.0 | 80.8 | + the fallback counter |
| `complex_at` (the amplitudes) | 262.4 | 205.1 | the log-polar TIR blend |
| `lookup_amplitudes` | 253.0 | 227.0 | the public door for those |

Each row re-measures the work of the rows above it, so the column is cumulative:
`locate` + `place` and the whole cell are the same work plus the media gate, and
they disagree by 5 %, which is the noise floor of a machine running four other
workers. Read the column as ±5 %, and an individual stage as up to ±50 % between
windows — the `axis` stage measured 12.6 and 27.8 ns in two quiet ones. The
totals are the stable part: `lookup` was 70.9 and 70.0 ns in those two windows.

Two findings, in order of size.

**The power path was reading the amplitude table.** `place` decided the
log-polar flag eagerly — four amplitude corners, eight `hypot`s — for a flag no
power lookup reads (`real_at` has no amplitude channel). On this table that is
four random probes of a 35 MB array, two of them a full cache line apart, in
the middle of a lookup whose answer needs only the 8.9 MB powers array: 40 ns of
the 79 ns `locate`+`place` took. The flag is now decided where the amplitudes are
read, in `complex_at`, and the three-fold repeat of the same check there (once in
`place`, once in `complex_at`, once inside `blend_complex`'s channel loop) is
gone.

**The rest of `place` was recomputing what the nodes already know.** The blend
coordinate `v = sign(1 − s²)·√|1 − s²|` with `s = n₁sinθ₁/n₂` needs `sin θ`,
which depends on the *angle alone*: the table now carries `sin θ` per cos θ node,
so two of the three square roots per cell are gone, and the media guard
(`lossless`) is hoisted so the three coordinates share one test. `real_at` builds
its four corners straight from the powers instead of staging them in a
`[[f64; 4]; 4]`, and `log_polar_blend` compares `|a|²` against `m²` instead of
calling `hypot` eight times — the same cells, since squaring is monotone on
non-negative reals and `0.5` is exact in both.

### 7.2 What the 130 → 190–300 ns change was

Neither. `9e8af25` and `0963484` have the same `lut.rs`, the same
`lut_tests.rs` and the same throughput test; checked out at `9e8af25` in a
worktree, the test gives **150.3, 153.4, 170.8 ns** today (three runs in the same
quiet window as the table above), and `0963484` gives 150–183 ns. The `130.4 ns`
was measured on a quieter machine than the `190–300 ns` baseline was, not on
cheaper code: the test is 20 MB of random reads into an 8.9 MB powers array, so
its cost follows whatever else is running. Every number in §7 is therefore
quoted against a same-window measurement of the pre-pass code, never against
§3's 130 ns.

### 7.3 The bench, three runs

`cargo test -p taffeta-coatings --release -- --ignored --nocapture --test-threads=1 throughput`,
interleaved new/old in one window, machine quiet (no `rustc` running) and the
three runs agreeing within 10 %:

| run | `9e8af25` (pre-pass) | this pass | build |
|---|---|---|---|
| 1 | 170.8 ns | 101.7 ns | 151.2 ms (464×301) |
| 2 | 153.4 ns | 105.7 ns | 147.1 ms |
| 3 | 150.3 ns | 122.7 ns | 150.3 ms |
| **median** | **153.4 ns** | **105.7 ns** | **150.3 ms** |

| target | baseline | goal | result | status |
|---|---|---|---|---|
| median lookup | 153.4 ns | ≤ 130 ns | **105.7 ns** (101.7–122.7) | met |
| stretch | | ≤ 100 ns | 101.7 ns (best run) | missed by 2 % |
| exact navette solve | 10.5–11.5 µs | unchanged | 10.6–12.8 µs | unchanged |
| build time | 141.6 ms (§3) / 146.9 ms (same window, `9e8af25`) | ≤ 1.2× | 147–151 ms in the bench window, **138.8 ms** in a later quiet one = 0.98× §3 | met |
| node count | 448×301 | — | 464×301 (`+16`, the graded grazing band) | — |
| measured error of the bench table | 8.26e-2 | no regression | **3.79e-2** | improved |
| grazing cell | `target_met = false` | met or bounded | graded: amplitude and power 8× better, phase gate reachable; the `r_p` zero still bounds `1e-3 rad` (§7.5) | bounded |

The 464×301 of the bench table is `+3.6 %` nodes over the old 448×301 — the
graded grazing band of §7.5 — and not a change in the build's cost per node.

### 7.4 What is left in the lookup

Two cache lines — three when the wavelength index is odd, since four `f64` per
node put a wavelength pair in one line only half the time — into the powers
array, about 60 ns of the 106, and roughly 45 ns of arithmetic on top of them.
The arithmetic is now under half of a lookup: the cos θ search over the graded
axis uses a bucket index (2048 buckets, `8 KB`) with a one- or two-node walk
instead of a nine-step binary search (15.6 → 7.4 ns), and `place` is down from
79 to 39 ns. The next 20 ns are the bilinear blend's own memory access, and they
are not reachable without a different table layout — a cell-major one would
quadruple the powers to 35 MB and make the miss worse.

`complex_at`, the door every polarized hit goes through, is still 165–205 ns
because the TIR segment blends in `(ln|r|, arg r)`: eight `atan2` and eight `ln`
per polar blend. Caching those per node would cost another 8.9 MB and one more
random line, so it is left as the next thing to do *if* a polarized trace is ever
lookup-bound. Under 1e-15 the number it returns is unchanged.

### 7.5 The grazing cell, graded

What the first cell from grazing actually contains is the **zero of `r_p`**: a
multilayer's p-reflectance minimum sits below `cos θ ≈ 0.05`, and the phase turns
over by π across it. That is why the cell could not pass a phase gate, and why
"more nodes everywhere" did not help: the zero is not at a fixed angle, it moves
with the wavelength.

Grading fixes what grading can. `CoatingLutBuilder::grazing_nodes(n)` adds
nodes at `cos₀ + (1 − cos₀)·(k/n)²` — the mirror image of what
`critical_nodes` does above a critical angle — and is on by default at
`DEFAULT_GRAZING_NODES = 32`, i.e. `+31` angle nodes for `+7 %` build time.
Measured on the 64-interval test grid at 540–560 nm:

| stack | amplitude, ungraded | graded | power, ungraded | graded |
|---|---|---|---|---|
| 12-layer Bragg mirror | 1.96e-2 | **2.42e-3** | 3.92e-2 | **4.78e-3** |
| quarter-wave AR (MgF2) | 1.56e-2 | **1.92e-3** | 3.11e-2 | **3.80e-3** |
| partial mirror | 1.11e-2 | **1.36e-3** | 2.23e-2 | **2.74e-3** |
| absorbing metal layer | 5.01e-3 | **1.12e-3** | 1.12e-2 | **2.02e-3** |

and the first cell itself, at its midpoint against the exact solve, on the
12-layer mirror: `2.02e-2` → **`1.26e-3`**, sixteen times quieter. On the
MgF2 stack the phase of the same cell goes `1.63e-2` → **`2.02e-3` rad**, i.e. a
`5e-3 rad` gate on the base grid now passes where it did not.

What grading cannot fix has a bound. With `r(cos θ) = c·(cos θ − z) + O(²)` about
the zero `z` in a cell of width `h`, the bilinear blend at the midpoint differs
from the exact value by `(h²/8)·r''`, and the phase error is that over `|r|`:

```text
|Δ phase| ≈ h²·|r''| / (8·|r(mid)|)      and the gate admits |r| ≥ PHASE_MIN_MODULUS
  ⇒  h ≤ √(8·ε·PHASE_MIN_MODULUS / |r''|)   for a tolerance ε.
```

With the mirror's measured `|r''| ≈ 3e4` (in `cos θ`) that is `h ≈ 1e-5` for
`ε = 1e-3 rad` — 100 000 angle nodes, five orders of magnitude more than a table
is for. So a `1e-3 rad` phase gate on a grid that includes `cos θ = 0` is out of
reach, and the builder says so: `target_met() == false`, the achieved
`2.51e-3 rad` on the table (`533×444` nodes after refinement), and the zero
located in §7.1's analysis. A `1e-2 rad` gate is reachable, and
`the_grazing_band_is_graded_and_the_zero_inside_it_bounds_the_phase` pins both
halves.

### 7.6 New tests

- `the_fast_lookup_is_the_pre_pass_lookup_bit_for_bit` (`lut.rs`): the pre-pass
  algorithm — binary search, `sin θ` recomputed per endpoint, corners staged in
  an array, `hypot` gate — is kept in the test module as an **oracle**, and
  every power and every amplitude it answers is compared with the table's bit
  for bit over 6 042 queries (random, every node, every midpoint, both sides,
  both polarizations). This is the "identical results" claim, measured.
- `the_bucket_walk_finds_the_cell_a_binary_search_finds` (`lut.rs`): the bucket
  index against a binary search on 9 274 probes — every node, one ulp either
  side of it, every midpoint, and the graded band's own distribution.
- `the_grazing_band_is_graded_and_the_zero_inside_it_bounds_the_phase`
  (`lut_tests.rs`), described in §7.5.
- `lookup_stage_costs` (`lut.rs`, `#[ignore]`d): the stage table of §7.1, one
  grep-able line plus the same command in its doc comment:
  `cargo test -p taffeta-coatings --release -- --ignored --nocapture --test-threads=1 lookup_stage_costs`.

`cargo test -p taffeta-coatings` → **63 passed, 0 failed, 2 ignored**: the three
tests above are new, and the two ignored ones are
`throughput_against_exact_navette` and the new `lookup_stage_costs`.
`cargo clippy -p taffeta-coatings --all-targets` → clean.
`cargo doc -p taffeta-coatings --no-deps` → no new warnings.
