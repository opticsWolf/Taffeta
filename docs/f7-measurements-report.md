# Hero ray seeds, and the benches for item F7

Branch `opticsWolf/w2-measurements`. No time in this report is a measurement.
The machine was shared while the work was done. The results table below is for
the coordinator to fill from a quiet run.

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

The `long` estimate comes from the plan ("over ten minutes" each). I did not run
those two sweeps.

### PGO on Linux

It needs CI, and I did not touch `.github/`. In the Linux x86-64 wheel job, or
on a Linux x86-64 machine with `cargo-pgo`, `llvm-tools-preview`, `maturin` and
numpy:

1. Build the plain wheel: `maturin build --release -m crates/taffeta-py/Cargo.toml --out dist-base`.
2. Build the PGO wheel: `WHEEL_OUT=dist-pgo scripts/pgo-wheel.sh build`.
3. Run `python scripts/pgo-compare.py --baseline dist-base/*.whl --pgo dist-pgo/*.whl`.

Both wheels must be built in the same container image. A shared CI runner gives
rough times only. The digest check is exact on any runner.

## 4. Results (to be filled)

| Measurement | Variant | Threads | Median | Spread (min–max) | Note |
|---|---|---|---|---|---|
| Hero N, flat index | N2 / N4 / N8 | 1 | | | |
| Hero N, flat index | N2 / N4 / N8 | all | | | |
| Hero N, N-BK7 | N2 / N4 / N8 | 1 | | | |
| Hero N, N-BK7 | N2 / N4 / N8 | all | | | |
| Differentials, curved plate | off / on | 1 | | | |
| Differentials, curved plate | off / on | all | | | |
| Differential estimator splat | | | | | |
| Jones pupil trace | 64, 256 × three masks | 1 | | | |
| `for_polarization` | 64, 256 × three masks | 1 | | | |
| Ghost screen | four coatings | 1 | | | |
| Ghost analysis | four coatings | all | | | |
| `ProjectingSensor` vs eyebox | see `BENCH` names | | | | |
| Sensor on the coherent detector | see `BENCH` names | | | | |
| Fringes per cell | 0.1 / 1 / 10 / 100 | | | | |
| Source points | 1 / 16 / 128 | | | | |
| O1 Stokes rotation | five cases | | | | |
| Facets §17.4 | | | | | |
| Facets §17.5 | | | | | |
| Facets §17.9 | | | | | |
| `k3_b1_table` | | | | | |
| `k3_uniformity_calibration_sweep` | | | | | |
| PGO, five workloads | baseline / pgo | 1 | | | |
| PGO, five workloads | baseline / pgo | all | | | |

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

## 6. Findings for the coordinator

1. **The energy cutoff can bias a hero trace.** `energy_cutoff` is an absolute
   weight. A split child carries about 1/N of its bundle's launch weight. In the
   N-BK7 cascade with 8192 bundles and a cutoff of 1e-6, N = 4 dropped 0.8 % of
   the input and N = 8 dropped 13 %. Y at N = 8 came out 38 % low, over 32
   source seeds. The ledger records it in `cutoff`, so nothing is lost silently.
   At 1e-9 the three widths agree. The bench uses 1e-9. The engine is unchanged.
   I did not check whether the 1e-6 in the cascade variance benches of the hero
   report drops enough to matter.
2. **Sensor film at mixed angles.** In the `sensor` bench, the sensor with a film
   costs far more on a cone of angles than at normal incidence. The film is
   probably solved once per new angle. The quiet run will give the size.
3. **Partial coherence.** Its cost seemed to grow with the fringes per cell. The
   quiet run should confirm it.

## 7. Not done

- No timing was taken as a result.
- The two long sweeps were not run.
- Nothing was run on Linux.
- The §17.7 row has no bench.

## 8. Proposed amendments

- `followup-plan-0.2.x.md`: mark "Hero ray seeds" done. Under F7, say the
  benches exist and the quiet run is what remains.
- `followup-plan-0.2.x.md`: add finding 1 as an open item (size S): document the
  absolute cutoff for hero traces, or scale it by the launch weight as an
  opt-in.
- `milestone-2-report.md` §17: after the quiet run, update §17.4, §17.5 and
  §17.9, including the columns in section 5.
- `results.md`: no figure moves because of the seed change.
