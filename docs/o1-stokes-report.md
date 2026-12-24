# O1: rotating detector Stokes once per beam and bin

Wave 3, item B3. Base: `14c503c2`. Uncommitted in worktree `wave3-o1`.

## Result

The polarized detector deposit costs about 0.69× what it did (0.65× in the one
run on a quieter machine: 6.27 → 4.07 µs for 366 hits, against the 3.92 µs
target). `S0` and the energy map are bit-identical. `S1`–`S3` agree with the
per-hit path to `4.9e-17` of the cell's `S0`.

**The change is in `Eyebox::accumulate`, not in the polygon deposit.** The task
and the plan place O1 in the polygon beam deposit, but the cost they quote
(366 hits, 6.13 µs) is the point-hit deposit, and the polygon deposit has
nothing to gain. See "Why not the polygon deposit".

## What changed

`crates/taffeta-waveguide/src/eyebox.rs`:

- `Eyebox::accumulate` sends polarized `SubBin::Nearest` deposits (the default
  binning) to a new private loop, `deposit_stokes_runs`.
- That loop sums `S1`–`S3` in the incidence basis for as long as consecutive
  hits share both the bit-exact direction and the bin. It then rotates the sum
  once and adds it to the map.
- Energy and `S0` do not depend on the basis. They continue from the map's own
  value, hit by hit in hit order, so their rounding is unchanged.
- The rotation is split out as `StokesRotation`; its formulas, the 16-slot
  direction cache and the exact `±z` cases are as before.

Runs are enough; no per-beam map is needed. In the benchmark trace the 366 hits
have 13 directions and 97 distinct (direction, bin) pairs, and arrive as 104 runs
of one direction. A beam that returns to a
bin later opens a second sum: one more rotation, same result.

Unchanged: the public API, the scalar deposit, the `SubBin::CloudInCell`
deposit (still rotated per hit), and `beam/coherence.rs`.

## Why not the polygon deposit

`CoherenceDetector::deposit_incoherent` (`beam/coherence.rs`) already projects
each beam's field onto the detector axes once, before its loop over bins. One
beam visits each bin at most once, so there is nothing to sum per (beam, bin),
and rotating per (beam, bin) would add rotations. Its `S0` also comes from that
projection, so replacing it by a rotated `DetectorBeam::stokes` would break the
bit-identity of `S0`.

On the 40-facet fixture it handles 7 beams in 3 directions, and its time is
within noise of `cell_map`, the energy-only deposit. The time goes into
polygon–rectangle overlaps.

## Validation

`eyebox::tests::summing_per_beam_and_bin_matches_the_per_hit_deposit` compares
the new map with the previous per-hit path, which it keeps as its oracle:

- 3 detector frames, two of them tilted; 24 beams × 40 hits each.
- Directions at exact `+z`, exact `−z`, and random up to 89°, from both sides.
- All beams overlap in a 4 × 3 map. Some hits miss the extent, some carry no
  Stokes vector, some are partially polarized.
- Three hit orders: beam after beam, interleaved and shuffled. Each is split
  over two `accumulate` calls into one map.
- Both binning modes.

| Quantity | Requirement | Worst seen |
|---|---|---:|
| Energy map | bit-identical to a scalar `Eyebox` | identical |
| `S0` | bit-identical to the per-hit path | identical |
| `S1`, `S2`, `S3` | ≤ 1e-14 of the cell's `S0` | 4.9e-17 |

Two deliberate faults were each caught: ignoring a direction change (`S1` off by
1.1e-2 of `S0`), and restarting `S0` from zero.

The older test of the rotation against field projection still passes
(1.14e-15 over 6,144 hits).

Gates:

- `cargo fmt --all --check`: clean.
- `cargo clippy --workspace --all-targets -- -D warnings`: clean.
- `cargo doc -p taffeta-waveguide --no-deps` with `-D warnings`: clean.
- `cargo test --workspace --no-fail-fast`: 1,409 passed, 87 ignored, **4 failed**.
  None is in `taffeta-waveguide`, and none comes from this change:
  - `taffeta`: `an_off_axis_instance_keeps_its_place`,
    `a_fold_mirror_and_its_break_fold_the_axis` and
    `mangin_mirror_focuses_and_its_return_leg_is_exported` fail the same way with
    the two source files restored to `14c503c2`.
  - `taffeta-seq`: `validation_rejects_a_malformed_prescription`. That crate does
    not depend on `taffeta-waveguide`; it was not rerun on the base.

## Benchmark

AMD Ryzen 9 5950X, Windows 11 Pro 26300, Rust 1.100.1 MSVC, release profile.
Three runs of 12 before/after pairs, alternating order, a fresh process per
sample, `RAYON_NUM_THREADS=1`, pinned to logical CPU 31 at high priority.
Values are medians in µs with `[min, max]`; "paired" is the median of the 12
after/before ratios.

| Run | Operation | Before | After | Paired | Min/min |
|---|---|---:|---:|---:|---:|
| 1 | Stokes deposit, 366 hits | 9.551 [9.117, 13.892] | 6.635 [6.263, 16.709] | **0.696** | 0.687 |
| 2 | Stokes deposit, 366 hits | 14.121 [8.773, 23.365] | 8.880 [6.504, 15.210] | **0.685** | 0.741 |
| 3 | Stokes deposit, 366 hits | 11.302 [9.121, 17.506] | 8.439 [6.149, 22.191] | **0.740** | 0.674 |
| 1 | Scalar deposit, 321 hits (control) | 4.585 [4.341, 8.997] | 4.746 [4.513, 11.968] | 1.054 | 1.039 |
| 2 | Scalar deposit, 321 hits (control) | 4.653 [4.267, 16.654] | 4.615 [4.420, 6.541] | 0.990 | 1.036 |
| 3 | Scalar deposit, 321 hits (control) | 5.159 [4.083, 12.038] | 5.366 [4.471, 20.634] | 1.141 | 1.095 |
| 1 | Polygon deposit, 7 beams (unchanged) | 6.939 [6.234, 10.971] | 7.303 [5.446, 10.547] | 1.059 | 0.873 |
| 2 | Polygon deposit, 7 beams (unchanged) | 8.271 [6.205, 21.527] | 9.681 [6.203, 13.118] | 1.027 | 1.000 |
| 3 | Polygon deposit, 7 beams (unchanged) | 7.541 [6.393, 13.636] | 9.099 [5.818, 14.983] | 1.124 | 0.910 |

**The machine was not quiet.** Other work held the CPU near 100 %, so absolute
times are about 1.5× the earlier reports' and the spread is wide. The ratio is
the usable figure. The same protocol gave, during development:

| Build | Stokes deposit, paired ratio, runs 1–3 | Scalar control |
|---|---|---|
| Same loop, before it was marked `inline(never)` | 0.688, 0.693, 0.662 | 1.038, 1.045, 1.078 |
| Loop as delivered | 0.721, 0.796, 0.705 | 1.027, 1.011, 1.029 |

Run 3 of the first row fell in a quieter period and is the only one comparable
with the published absolute numbers: 6.267 [6.105, 10.735] → 4.072
[4.034, 7.454] µs. That build differs from the delivered one only by the
attribute, which was added because the scalar control had moved.

The full `reweight_incidence_perf` harness, one pair per run, three runs, gave
0.665, 0.697 and 0.862 for the Stokes deposit.

A first version that kept pending sums inside the shared per-hit deposit was
correct but slower (6.10 → 7.61 µs at the minimum, scalar 2.84 → 3.79 µs) and
was dropped.

## Reproducing

From the repository root, in Git Bash. The "before" binary is this tree's
harness on the old `eyebox.rs`:

```sh
F=crates/taffeta-waveguide/src/eyebox.rs
B="cargo test --release -p taffeta-waveguide --test beam_reweight --no-run"
mkdir -p target/o1
$B                       # prints the executable; copy it to target/o1/after.exe
cp $F target/o1/eyebox_new.rs
git show 14c503c2:$F > $F
$B                       # copy the executable to target/o1/before.exe
cp target/o1/eyebox_new.rs $F

# One sample. Alternate before/after, 12 pairs per run, three runs.
RAYON_NUM_THREADS=1 target/o1/before.exe stokes_deposit_perf --exact --ignored --nocapture
RAYON_NUM_THREADS=1 target/o1/after.exe  stokes_deposit_perf --exact --ignored --nocapture

cargo test --release -p taffeta-waveguide --lib eyebox -- --nocapture
```

For pinning, start each sample from PowerShell and set `ProcessorAffinity` to
`0x80000000` and `PriorityClass` to `High` on the process.

`stokes_deposit_perf` is a new ignored test that runs only the deposit rows of
`reweight_incidence_perf` (about 1 s). Output columns: `facet40.point.true` is
trace µs, deposit µs, hits, directions; `facet40.polygon` is deposit µs, then
`cell_map` µs. Both rows also print in the full harness, whose `point` lines
gained the direction count at the end.

## Limitations

- The gain depends on how many consecutive hits share direction and bin. Here a
  direction run averages 3.5 hits; runs of direction and bin were not counted.
  A trace whose consecutive hits always change direction or bin gets no saving from the sums; that case was tested for correctness, not timed.
- `SubBin::CloudInCell` is not faster.
- One fixture was timed. The busy-machine runs above are superseded for absolute
  times by the quiet repeat below.
- The scalar control reads 0–5 % slower in most runs. Its code is unchanged
  apart from one branch per `accumulate` call; this is not separable from noise
  and code placement here.

## Quiet repeat, 2026-12-24

Same host and protocol, no other process busy, `before` as above and `after`
built from the 0.2.0 release code at `e04dbd42`. Medians in µs, `[min, max]`.

| Run | Operation | Before | After | Paired | Min/min |
|---|---|---:|---:|---:|---:|
| 1 | Stokes deposit, 366 hits | 6.135 [6.031, 6.886] | 4.013 [3.970, 4.083] | **0.656** | 0.658 |
| 2 | Stokes deposit, 366 hits | 6.091 [5.984, 6.276] | 4.038 [3.960, 4.092] | **0.660** | 0.662 |
| 3 | Stokes deposit, 366 hits | 6.145 [6.038, 6.321] | 4.023 [3.964, 5.522] | **0.660** | 0.657 |
| 1 | Scalar deposit, 321 hits (control) | 2.691 [2.670, 2.805] | 2.651 [2.623, 2.748] | 0.981 | 0.982 |
| 2 | Scalar deposit, 321 hits (control) | 2.696 [2.688, 2.727] | 2.657 [2.634, 2.795] | 0.985 | 0.980 |
| 3 | Scalar deposit, 321 hits (control) | 2.707 [2.691, 3.926] | 2.653 [2.621, 2.743] | 0.982 | 0.974 |
| 1 | Polygon deposit, 7 beams (unchanged) | 3.790 [3.775, 3.900] | 3.771 [3.738, 4.003] | 0.993 | 0.990 |
| 2 | Polygon deposit, 7 beams (unchanged) | 3.798 [3.758, 3.889] | 3.769 [3.741, 3.916] | 0.995 | 0.996 |
| 3 | Polygon deposit, 7 beams (unchanged) | 3.792 [3.757, 3.887] | 3.776 [3.745, 3.875] | 0.994 | 0.997 |

## Proposed results amendment (for the coordinator)

In `docs/results.md`, replace the open row "Detector Stokes deposit cost after
the cached rotation" with:

> | Detector Stokes deposit cost, O1 | `<commit>` | Consecutive hits sharing a direction and a bin are summed in the incidence basis and rotated once, in `Eyebox::accumulate` (`SubBin::Nearest`). `S0` bit-identical, `S1`–`S3` within `4.9e-17` of `S0`. Paired after/before `0.70`, `0.69`, `0.74` over three runs on a loaded host; `6.27 → 4.07 µs` per 366 hits in one quieter run | **done; absolute time to be confirmed on a quiet machine** | `o1-stokes-report` |

And add to "Rejected or missed":

> | O1 in the polygon deposit | it already projects once per beam and each beam meets a bin once; 7 beams, time within noise of `cell_map` | none | not changed | `o1-stokes-report` |

In `docs/plan-2026-12.md` and `docs/implementation-plan-0.2.0.md` (B3), the
wording "polygon beam solver" / "in the beam solver" should read "in the
point-hit `Eyebox` deposit".
