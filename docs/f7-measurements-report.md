# Hero ray seeds, and the benches for item F7

Branch `opticsWolf/w2-measurements`. The machine was shared while the benches were
written. The times in section 4 and at the end of section 5 come from a later quiet
run of the merged code.

## 1. Hero ray seeds

Commit `a381a5ec`.

**The overlap.** `tests/hero_seeds.rs` traces 1024 identical rays through eight
partly reflecting planes with roulette. It compares base seed `s` with
`s + 0x9E37_79B9_7F4A_7C15`, shifted by one ray. Before the fix all 1023
shifted pairs were identical, scalar and polarized.

**The fix.** `trace_hero`, `trace_hero_polarized` and
`trace_hero_polarized_unpolarized` now seed ray `i` with
`Rng::stream_seed(base_seed, i)`. The three tests pass. They also check that a
batch ray uses the stream of its index, and that both states of an unpolarized
ray use one stream when the ray splits.

**The second use.** `hero_seed_for(child draw, s)` seeds the copies of one
weight-window split. Its formula is unchanged, so split copies are bit for bit
as before. It is safe: its first argument is a random draw, not a caller's base
seed. It is renamed `split_copy_seed`, and the comment that said it matched
`trace.rs` is replaced.

**Checks.** Deterministic runs draw nothing and are unchanged.
`cargo test --release -p taffeta-waveguide --no-fail-fast` after the fix: 382
passed, 0 failed, 55 ignored. No statistical test failed, so no limit was
touched and no 32-seed bias study was needed.

**Documented figures that move: none.** The tables in the hero report use
deterministic traces. The Python hero and colour examples do not use roulette.
The hero roulette tests document pass or fail limits only. The viewer's facet
presets do use roulette, but the only documented figures for them are times.
Those times are in `viewer/taffeta-viewer/colour-report.md`.

**Seen, not changed.** In the weight-window path, sibling branches clone the
parent's generator. A reflected and a transmitted child that both split get the
same draw, so their copies use the same streams. This adds correlation, not
bias. It was so before this change.

## 2. Benches

Every new bench is an `#[ignore]`d release test. It interleaves its variants,
rotates which one runs first, and prints `BENCH` lines with median, minimum and
maximum. `tests/support/bench.rs` holds that code. `check:` lines hold the
answers. Each new bench ran once here and passed its checks.

| Measurement | Group | What it compares | What it checks |
|---|---|---|---|
| Hero N = 2, 4, 8 | `hero` | the coated cascade, flat index and N-BK7, 8192 bundles, one and all threads | the three widths give the same XYZ to 1e-3; nothing is dropped by the cutoff |
| Differentials, curved plate | `differentials` | off and on, 65 536 rays, one and all threads; the estimator splat alone | the hits are equal; every hit has a footprint |
| Jones pupil and ridge mask | `pupil` | 64 and 256 samples a side; no ridge, 20 µm, 8 pitches; trace and `for_polarization` | an unmasked cell is bit for bit the same |
| Ghost screen, coated | `ghost` | uncoated, ideal, solved film with and without cache; screen and full analysis | 55 queries; the same 45 ghosts; lower scores with a film; the cache changes nothing |
| `ProjectingSensor` and eyebox | `sensor` | eyebox scalar and Stokes, bare sensor, sensor with film and mosaic; two angle sets, two splats | the ledger closes; bare sensor and eyebox agree at normal incidence |
| Coherent detector, sensor and fringes | `coherence` | plain and sensor; 0.1, 1, 10 and 100 fringes a cell | equal maps with a bare sensor; the departure from the incoherent sum stays under its bound |
| Source points | `source_points` | the existing `bench_source_points`, 1, 16 and 128 points | as that bench |
| O1 Stokes rotation | `stokes` | direction and bin fixed or changing at every hit, against scalar | the same sums as one hit per call, to 1e-9 |
| Facet arrays | `facets` | four existing benches, see below | as those benches |
| Long sweeps (opt-in) | `long` | `k3_b1_table`, `k3_uniformity_calibration_sweep` | as those tests |
| PGO wheel (opt-in) | `pgo` | `scripts/pgo-compare.py`: five workloads, one and all threads | the two wheels give identical digests |

### Why the old differential bench reads below one

`bench_curved_plate_differentials_cost` always runs "off" first. That run comes
straight after the single-threaded estimator pass and after the previous results
are dropped. It is a parallel batch of only 4096 rays, a few milliseconds long.
So the order and the start-up of the thread pool decide much of the ratio.
Swapping the order changed it widely. On one thread, differentials clearly cost
time in both orders. I did not isolate whether thread wake-up or memory is the
larger part. The new bench swaps the order every round, uses 16 times as many
rays, runs nothing in between, and also measures one thread. The old bench is
left as it was.

## 3. How to run

On a quiet machine, from the repository root, in Git Bash or PowerShell:

```
python scripts/f7-bench.py                 # every group but `long` and `pgo`
python scripts/f7-bench.py hero ghost      # a subset
python scripts/f7-bench.py --list          # the cargo command of every group
python scripts/f7-bench.py long
```

Each group runs three times. Everything goes to
`target/f7-bench/f7-<time>.txt`. Progress goes to the terminal.

For the PGO group, use a Python that has numpy. Build two wheels from the same
commit:

```
maturin build --release -m crates/taffeta-py/Cargo.toml --out dist-base
WHEEL_OUT=dist-pgo bash scripts/pgo-wheel.sh build
python scripts/f7-bench.py pgo --baseline dist-base/<wheel> --pgo dist-pgo/<wheel>
```

The PGO training workload is unchanged.

Rough run time for three runs, from the busy machine, without building:

| Group | Time | Group | Time |
|---|---|---|---|
| `hero` | 2 min | `source_points` | 0.5 min |
| `differentials` | 0.5 min | `stokes` | 1.5 min |
| `pupil` | 3 min | `facets` | 1 min |
| `ghost` | 0.5 min | `pgo` | 5 min, after the two builds |
| `sensor` | 1 min | `long` | over 1 h |
| `coherence` | 0.5 min | all default groups | about 10 min |

`long` holds two sweeps: 24 min for `k3_b1_table` and 80 min for
`k3_uniformity_calibration_sweep`.

### PGO on Linux

It needs CI, and I did not touch `.github/`. In the Linux x86-64 wheel job, or
on a Linux x86-64 machine with `cargo-pgo`, `llvm-tools-preview`, `maturin` and
numpy:

1. Build the plain wheel: `maturin build --release -m crates/taffeta-py/Cargo.toml --out dist-base`.
2. Build the PGO wheel: `WHEEL_OUT=dist-pgo scripts/pgo-wheel.sh build`.
3. Run `python scripts/pgo-compare.py --baseline dist-base/*.whl --pgo dist-pgo/*.whl`.

Both wheels must be built in the same container image. A shared CI runner gives
rough times only. The digest check is exact on any runner.

## 4. Results

Quiet run on 2026-12-24 at `aefc9f39`, Windows 11, 32 logical CPUs, three runs one
after another. A value is the median of the three run medians, in ms unless the row
says otherwise. The spread is the fastest and slowest single round of all runs.
Another project's compiler showed up in two of the samples taken every ten seconds,
during the `coherence` group. The medians of its three runs agree within 5 %.

**Hero width, 8192 bundles**

| Scene | Threads | N = 2 | N = 4 | N = 8 |
|---|---|---|---|---|
| flat index | 1 | 320 (307–325) | 619 (598–625) | 1217 (1179–1264) |
| flat index | 32 | 28.5 (27.9–30.6) | 55.4 (53.1–57.6) | 110 (106–114) |
| N-BK7 | 1 | 346 (321–370) | 683 (635–709) | 1382 (1321–1418) |
| N-BK7 | 32 | 30.1 (29.5–37.7) | 59.1 (57.3–61.2) | 121 (118–137) |

The time grows in step with N, also at a flat index, where a bundle has 12.1
interactions at N = 4 and at N = 8. So on this coated scene wider bundles save almost
no time per wavelength. The cost sits in work done once per wavelength. The film
solves are the likely part, but the bench does not separate them.

**Differentials on the curved plate, 65 536 rays**

| Threads | Off | On | Ratio |
|---|---|---|---|
| 1 | 63.0 (61.9–67.6) | 83.6 (81.4–88.2) | 1.33 |
| 32 | 9.27 (8.54–11.5) | 11.0 (10.2–13.5) | 1.19 |

The estimator's splat takes another 2.3 (2.1–3.7). The older 0.88–0.90× was an
artefact of the order of the runs.

**Jones pupil, one thread**

| Samples a side | One pupil traced | Ridge 20 µm | Ridge 8 pitches | One `for_polarization` |
|---|---|---|---|---|
| 64 | 29.6 (29.0–36.3) | 29.7 (29.0–37.2) | 26.4 (25.8–32.9) | 0.055 (0.043–0.10) |
| 256 | 472 (467–480) | 471 (466–479) | 461 (450–471) | 1.54 (1.32–1.64) |

About 7.2 µs a sample. The ridge mask costs nothing measurable. A wide ridge saves
the samples it covers.

**Ghosts of ten surfaces**

| Coating | One screen, µs | Full analysis, ms |
|---|---|---|
| none | 9.0 (8.8–9.2) | 12.1 (8.2–14.7) |
| ideal | 7.7 (7.5–8.0) | 12.8 (8.3–15.1) |
| film, solved each time | 251 (237–272) | 169 (112–200) |
| film, cached | 11.1 (10.9–11.3) | 72 (69–75) |

A coated screen stays under the 1 ms target even without the cache. In the full
analysis the cached film costs six times the bare lens.

**`ProjectingSensor` against the eyebox, 100 000 hits, nearest cell**

| Angles | Eyebox, scalar | Eyebox, Stokes | Sensor, bare | Sensor, film and mosaic |
|---|---|---|---|---|
| normal incidence | 9.2 (7.4–11.3) | 14.5 (12.7–16.7) | 21.0 (20.2–22.1) | 45.9 (44.6–47.5) |
| cone of 30° | 11.1 (8.5–11.9) | 17.9 (15.2–18.8) | 21.6 (20.9–23.9) | **497** (493–509) |

`CloudInCell` differs by less than 10 %. The bare sensor costs 1.2 to 1.5 times the
Stokes eyebox. A film at mixed angles costs 28 times, about 5 µs a hit, because every
new angle is solved again: the film cache matches exact angles only. A `CoatingLut`
should avoid that, and `SensorResponse` accepts one. That was not timed.

**Coherent detector**

| 6 beams, 128 × 128 cells | Plain | With a sensor |
|---|---|---|
| incoherent | 17.3 (16.9–20.7) | 17.3 (16.8–17.9) |
| coherent | 118 (114–128) | 116 (114–123) |
| partially coherent, 2 nm | 196 (193–220) | 197 (190–209) |

| 2 beams, 32 × 32 cells, fringes per cell | 0.1 | 1 | 10 | 100 |
|---|---|---|---|---|
| coherent | 1.23 | 1.14 | 1.15 | 1.15 |
| partially coherent | 1.44 | 1.53 | 3.15 | 19.6 |

The sensor adds nothing measurable. Partial coherence grows with the fringes per
cell and reaches 17 times the coherent cost at 100.

| Source points | Beams | Before F1 | `accumulate` | Complete group | Speed-up |
|---|---|---|---|---|---|
| 1 | 18 | 0.175 | 0.162 | 0.161 | 1.1 |
| 16 | 288 | 21.6 | 2.56 | 2.47 | 8.6 |
| 128 | 2284 | 1389 | 19.7 | 19.2 | 70 |

**O1, Stokes deposit against scalar, 1 000 000 hits**

| Hits | Stokes | Scalar | Ratio |
|---|---|---|---|
| one direction, one bin | 7.6 (7.2–8.2) | 10.0 (9.5–10.6) | 0.75 |
| one direction, a new bin each | 8.9 (8.5–9.5) | 9.7 (9.2–10.3) | 0.91 |
| 8 directions, one bin | 42.4 (40.7–43.0) | 9.6 (9.1–10.0) | 4.4 |
| 8 directions, a new bin each | 42.1 (40.7–43.0) | 9.6 (9.3–10.1) | 4.4 |
| 4096 directions, a new bin each | 60.0 (57.7–61.7) | 9.6 (9.2–10.1) | 6.2 |

So the cost comes from a change of direction, at 42 to 60 ns a hit, and not from a
change of bin.

**Facet arrays.** See section 5.

**PGO wheel.** Commit `9ee92e98`, Windows, 32 threads, three runs of seven rounds.
The figures are the speed of the PGO wheel over the ordinary one, one per run. Above 1
means that PGO is faster. Both wheels gave identical digests in every case.

| Workload | One thread | All threads |
|---|---|---|
| Slab | 1.083 / 1.107 / 1.096 | 0.998 / 1.043 / 0.981 |
| Hero cascade | 1.033 / 1.016 / 1.018 | 0.981 / 0.998 / 0.990 |
| Facet tree | 1.049 / 1.054 / 1.049 | 1.048 / 1.016 / 1.015 |
| Facet, polarized | 1.016 / 0.995 / 1.017 | 0.997 / 1.005 / 0.971 |
| Sequential | 1.000 / 0.984 / 0.975 | 0.988 / 0.969 / 0.966 |

The earlier +10.3 % on the slab repeats, but only on one thread. With all threads the
facet tree gains about 2 %, and the sequential trace loses about 3 %. The PGO wheel is
5 % larger (5.67 MB against 5.40 MB), and training and building it took 579 s. On this
machine PGO is not worth making the default. It stays opt-in. Linux was not measured.

### The two long sweeps

**`k3_b1_table`, three runs of 24 min.** The seeded columns are the same in every
run. "Rays" is the median over 16 seeds of what a 1 % request took.

| Scene | Sequence | Rays (range) | Time, ms, three runs | Measured error (range) | Seeds that stopped |
|---|---|---|---|---|---|
| 40 facets | `Pseudo` | 18,944 (14,080–21,760) | 38,041 / 37,412 / 39,277 | 0.96 % (0.51–1.61) | 16 of 16 |
| 40 facets | `Sobol` | 1,024 (1,024–1,536) | 2,012 / 2,012 / 2,035 | 0.76 % (0.51–1.34) | 16 of 16 |
| 2-D | `Pseudo` | 1,024 (1,024–1,280) | 4,231 / 4,305 / 4,274 | 0.70 % (0.20–1.17) | 16 of 16 |
| 2-D | `Sobol` | 1,024 (1,024–1,024) | 4,190 / 4,356 / 4,222 | 0.42 % (0.22–0.61) | 16 of 16 |

- On 40 facets Sobol needs **18.5 times fewer rays**. The old figure was 20.5, from
  20,992 `Pseudo` rays. The `Pseudo` points have had their own seed domain since then.
- On the 2-D scene both sequences stop at the smallest run, four batches of 256, so this
  table shows no difference in rays. At a batch of 64 it is 1.83 times
  ([small items](followup-small-items-report.md)).

**`k3_uniformity_calibration_sweep`, 80 min.** Measured over estimated error, 32 seeds,
against 262,144 Sobol rays. 1 is perfect, and above 1 the error bar is too small.

| Batches | Jackknife, min/max | Jackknife, CV | Per-batch spread, min/max |
|---|---|---|---|
| 4 | 0.835–1.262 | 0.926–1.367 | 0.836–1.264 |
| 8 and more | 0.857–1.159 | 0.827–1.183 | 0.914–1.196 |

From eight batches on, every figure lies within 0.8–1.25, so `MIN_UNIFORMITY_BATCHES = 8`
stands. At four batches Sobol on the 2-D scene falls outside. The range of the K3 review
was 0.830–1.224 for min/max and 0.746–1.043 for CV.

## 5. Facet arrays: which command gives which figure

All are tests in `crates/taffeta-waveguide/tests/facet_array.rs`. The `facets`
group runs the four of them.

| Milestone report | Test |
|---|---|
| §17.4 rows (one-batch time, batches, time for 1 %) | the second table of `error_against_time_on_the_facet_array`; the deterministic `1e-7` row is the 40-facet row of `the_target_table` |
| §17.5 table (10 to 40 facets, and 2-D) | `the_target_table` |
| §17.9 request table | `trace_to_target_on_the_facet_array` |
| §17.9 reduced-fixture study | `target_requests_on_the_reduced_fixture` |

**Missing.** §17.7's "one surface look-ahead" row needs a temporary code change,
and no bench does it. §17.6 is worked out by hand from §17.3 to §17.5. The
existing benches print single times or their own medians, so the spread comes
from the three runs.

**The answers have changed, not only the times.** §17.4 and §17.5 were measured
before the coupler fix. These columns are seeded and do not depend on the
machine:

| Facets | Tree hits per ray, report → now | One-batch RMS, report → now | Batches for 1 %, report → now |
|---|---|---|---|
| 10 | 112 → 118 | 3.09 % → 2.84 % | 10 → 8 |
| 20 | 272 → 6576 | 9.46 % → 6.24 % | 90 → 39 |
| 30 | 10 435 → 13 903 | 5.53 % → 3.10 % | 31 → 10 |
| 40 | 19 066 → 23 693 | 3.94 % → 9.76 % | 16 → 95 |
| 26 (2-D) | 72 697 → 74 331 | 42.24 % → 39.61 % | 1785 → 1569 |

The 20-facet cutoff for 1 % also moved, from `1e-4` to `1e-7`. At 40 facets the
eyebox-aware draw needs about six times as many batches as the report says. So
the verdict in §17.4 and the crossover in §17.5 have to be judged again from the
quiet run. The §17.9 request for 1 % now stops after a median of 83 batches,
where the report says 56.

**Quiet run, and the verdict.** The deterministic column is the coarsest cutoff that
reaches 1 % RMS, and "extrapolated" is the draw's one-batch error scaled up.

| Facets | Deterministic, ms | Draw, extrapolated, ms | Draw, stopped by its own spread, ms |
|---|---|---|---|
| 10 | 0.17 (0.15–0.18) | 0.9 (0.9–1.0) | — |
| 20 | 4.51 (4.46–4.53) | 7.9 (7.9–8.5) | — |
| 30 | 9.68 (9.46–9.70) | 2.6 (2.5–2.6) | — |
| 40 | 17.1 (17.0–17.2) | 35.7 (35.1–36.9) | 35.6 (35.0–37.1), 83 batches |
| 26 (2-D) | 54.8 (54.3–55.4) | 192 (175–197) | — |

- At 40 facets the deterministic trace is **2.1 times cheaper** than the draw at 1 %.
  The milestone report's §17.9 and `results.md` had already withdrawn the draw's 2.8×
  and put the deterministic trace 1.8 times ahead. That verdict stands.
- Do not read a crossover off the extrapolated column. It rests on one batch, whose
  error is luck: 9.76 % here where the spread says 8.8 %, and 3.94 % in the old table
  where the spread said 7.7 %. The 30-facet row, where the draw seems to win by 3.7,
  has the same weakness and was not checked with the stopping rule.
- A 0.5 % request takes 137 ms (135–141) and 311 batches.

## 6. Findings for the coordinator

1. **The energy cutoff can bias a hero trace.** `energy_cutoff` is an absolute
   weight. A split child carries about 1/N of its bundle's launch weight. In the
   N-BK7 cascade with 8192 bundles and a cutoff of 1e-6, N = 4 dropped 0.8 % of
   the input and N = 8 dropped 13 %. Y at N = 8 came out 38 % low, over 32
   source seeds. The ledger records it in `cutoff`, so nothing is lost silently.
   At 1e-9 the three widths agree. The bench uses 1e-9. The engine is unchanged.
   The hero report's two cascade comparisons at 1e-6 were checked later and are not
   affected.
2. **Sensor film at mixed angles.** In the `sensor` bench, the sensor with a film
   costs far more on a cone of angles than at normal incidence. The film is
   solved once per new angle. It is 28 times the Stokes eyebox (section 4).
3. **Partial coherence.** Its cost grows with the fringes per cell (section 4).

## 7. Not done

- Nothing was run on Linux.
- The §17.7 row has no bench.

## 8. Proposed amendments (applied 2026-12-24)

- `followup-plan-0.2.x.md`: mark "Hero ray seeds" done. Under F7, say the
  benches exist and the quiet run is what remains.
- `followup-plan-0.2.x.md`: add finding 1 as an open item (size S): document the
  absolute cutoff for hero traces, or scale it by the launch weight as an
  opt-in.
- `milestone-2-report.md` §17: after the quiet run, update §17.4, §17.5 and
  §17.9, including the columns in section 5.
- `results.md`: no figure moves because of the seed change.
