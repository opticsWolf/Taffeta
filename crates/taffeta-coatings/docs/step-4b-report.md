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
unchanged at 11 µs (15.6 µs in the first run). The spread between runs is larger
than for the tracer benchmarks. It has not been investigated whether the gap to
130 ns is real (for example the phase gates or the TIR segment's log-polar blend
on the hot path) or the effect of the surrounding test binary. Quote "about 50×
faster than an exact solve" until it has been profiled.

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

- The **first cell from grazing** is where every stack is worst: `r_p` can cross zero
  inside it (`2.3e-2` for the Bragg mirror from the second cell on, `3.0e-1` in the
  first), and on a TIR side the reflection phase turns over by π there. The powers
  are less affected but not exact inside that cell. A phase gate on a table that
  includes `cos θ = 0` can therefore be unreachable; tabulate from `cos θ = 0.05` or
  so, or let per-cell refinement put nodes there.
- A **phase target of `1e-3 rad` at `cos θ = 0`** on a mirror stays out of reach
  within the round budget: the π turnover needs several halvings. The builder reports
  `target_met() == false` and the achieved number rather than claiming otherwise.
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
