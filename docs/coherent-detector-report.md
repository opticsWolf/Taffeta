# Coherent detector: speed, crossing beams and a projecting sensor

Items F1, F2 and F3 of the [0.2.x follow-up plan](followup-plan-0.2.x.md), built
on `8405a854`. Scope: `taffeta-waveguide` only. The plan, the results and the
register were not edited; proposed amendments are at the end.

| Item | Commit |
|---|---|
| F1, incremental deposits | `176028ee` |
| F2, exact interference of crossing beams | `39e21b15` |
| F3, projecting sensor | `a86abb48` |

All errors below are relative to the incoherent energy of the cell, or to the
polygon area, unless stated otherwise.

## F1. Speed and memory

### What changed

Each cell of a coherent or partially coherent `CoherenceDetector` keeps its
Hermitian 2×2 coherency matrix. `accumulate` adds the new beams' powers and
their interference with each other and with the kept beams of the same key.
Beams of other keys are not visited. `energy_map()` and `stokes_map()` are
updated in the same call.

New calls:

| Call | Purpose |
|---|---|
| `accumulate_complete_group(scene, traces, source_point, polarization_state)` | Adds a finished group and keeps no beams. Takes references or owned traces, so traces can be made on the fly. Wavelengths may be mixed. |
| `kept_beams()`, `kept_bytes()` | Beams kept for later calls, and their size with polygons |

**Key rules.**

- `accumulate` may use its keys in any order, for example A, B, A.
- A completed key is closed. Using it again, by either call, is an error.
- A key that `accumulate` has used cannot be completed. That holds even if none
  of its beams reached the detector, so the rule does not depend on the data.
- The rules are the same in `Incoherent` mode. A program therefore does not
  start failing when only the mode is changed.

**Errors.** Everything that can fail runs before the maps are touched. A failed
call leaves maps, kept beams and keys as they were.

### Checks

| Check | Result |
|---|---|
| Against the old full recompute after every one of seven calls: keys A, B, A, C, B, A and a second wavelength; 122 beams; coherent and partially coherent | 2.3e-15 with F1 alone, 3.1e-14 with F2 (limit 1e-12) |
| The same for crossing beams with alternating keys, in F2 | 7.4e-16 |
| Complete groups against separate calls, all modes | 8.6e-16 |
| `Incoherent` against `cell_map` | bit-identical, existing test |
| Failed calls, including one that fails on its second trace | all maps unchanged, bit for bit |

The old algorithm is kept in `src/beam/coherence/oracle.rs`, compiled for tests
only.

### Time and memory

Pupil expander, 28 × 6 cells, about 18 beams per source point, one trace per
source point, coherent mode, release build. Old and new are interleaved in each
of seven rounds. Tracing is not timed. The table gives the median ratio old/new
of each of three runs with the final code, and the range over all 21 rounds.

| Source points | Old, ms | `accumulate`, old/new | Range | Complete group, old/new | Range |
|---|---|---|---|---|---|
| 1 | 0.18–0.39 | 1.08, 1.01, 1.14 | 0.34–1.45 | 1.09, 1.11, 1.15 | 0.74–2.86 |
| 16 | 27–96 | 10.8, 6.2, 10.4 | 3.1–21.6 | 12.5, 6.2, 10.8 | 1.3–25.6 |
| 128 | 2295–3008 | 86, 91, 69 | 47–147 | 67, 101, 68 | 37–161 |

The machine was shared with other workers, and the spread shows it. With F1
alone, on a calmer machine, the medians were 1.14–1.16, 7.6–9.0 and 70–83 for
`accumulate`. The exact integral of F2 has no visible cost on this scene.

| Source points | Kept beams and bytes, old and `accumulate` | Complete group |
|---|---|---|
| 1 | 18, 3 600 | 0, 0 |
| 16 | 288, 57 600 | 0, 0 |
| 128 | 2 284, 456 800 | 0, 0 |

Bytes cover the beams and their polygons. The cell matrices add 32 bytes per
cell in the coherent modes. A completed group leaves one small map entry per
key.

To repeat the measurement, on a quiet machine:

```sh
cargo test --release -p taffeta-waveguide --lib beam::coherence::oracle::bench_source_points -- --exact --ignored --nocapture
```

One run takes about 20 to 30 seconds after the build.

### Limits

- Calls that share one key still cost more as the key's kept beams grow, because
  every pair interferes.
- The deposit runs on one thread.

## F2. Exact interference of crossing beams

### What changed

The path difference of two plane waves is `L₀ + g·r` on the detector. The new
module `src/beam/phase_integral.rs` integrates it over each overlap polygon,
holes included.

- **Coherent, closed form.** The divergence theorem turns the integral into a sum
  over edges. Each edge contributes a phase at its midpoint and a sinc.
- **Coherent, series.** The edge terms grow like `1/|k|` while the result does
  not, so digits cancel at small gradients. There a power series is used.
- **The switch.** Both forms get a round-off estimate from the size of their own
  terms: the sum of edge fluxes over `|k|²`, and the fan area times `exp(κ)`, with
  `κ` the largest phase from the centroid. The smaller estimate wins. For a
  square cell the switch lies near 0.2 fringes per cell.
- **Partially coherent.** The integral runs along the gradient, piece by piece
  between vertex projections, with 16-point Gauss–Legendre panels. A panel is at
  most 1.5 fringes and 1.5 coherence lengths long, which bounds the rule's error
  by 2e-18 of the panel.
- **Skipped weight.** Paths beyond nine coherence lengths are left out. Their
  weight is below 2.6e-18, so at most that share of the area is lost.
- **Constant part.** `L₀` and the products `g·r` are reduced modulo the wavelength
  before the phase is taken, and the rounding errors of the products are kept.
  All cells therefore see one consistent phase.

### Checks

Integrals on their own, cells of 0.1 mm. The references are products of sinc
functions, or quadrature written in the test.

| Check | Worst error |
|---|---|
| Rectangles, axis-aligned and turned; gradients along x, along y, oblique, parallel and perpendicular to a turned edge; 1e-7 to 100 fringes per cell, 3 183 densities | 1.6e-15 |
| Triangle, concave L, square with a turned hole | 8.7e-16 |
| Sliver, 1000 : 1 | 9.6e-15 |
| Partially coherent, the same four shapes, widths 0.5, 20 and 500 nm | 2.8e-14 |

There is no dip near the switch. The closed form alone would have one:

| Fringes per cell, decade from | Used here | Closed form alone |
|---|---|---|
| 1e-7 | 1.2e-15 | 8.9e-10 |
| 1e-5 | 1.3e-15 | 1.0e-11 |
| 1e-4 | 1.4e-15 | 7.4e-13 |
| 1e-3 | 1.4e-15 | 7.4e-14 |
| 1e-2 | 1.6e-15 | 5.0e-15 |
| 1e-1 | 1.4e-15 | 1.6e-15 |

Through the tracer and the detector:

| Check | Result (limit 1e-12) |
|---|---|
| Two crossing beams against the analytic cell average, 1e-7 to 100 fringes per cell, dense from 1e-5 to 1e-2, three azimuths | 1.4e-13 |
| Total energy for 1 × 1 to 40 × 40 cells: a triangle crossing a holed square, four angles, three modes | 2.1e-14 |
| Parallel beams against the centroid rule | 3.1e-14 |
| Narrow line (1e-9 nm) against coherent | identical |
| Wide line (500 nm) against incoherent, path differences above 30 wavelengths | 2.2e-16 |

The old centroid rule was off by up to 1.4 times the incoherent energy for cells
of 240 µm, 0.98 for 5 µm and 0.035 for 0.17 µm. The test scene has three beams
with fringes about 1 to 12 µm wide.

### Limits

- The path difference itself is a double. One unit in the last place of 1 mm is
  about 3e-12 rad at 500 nm. For path differences of several millimetres this
  exceeds the integration error. It shifts the whole pattern, not single cells,
  and it was there before.
- For an overlap much thinner than the cell, the relative error grows with the
  round-off of the vertices. The energy involved is small in proportion.
- The partially coherent cost grows with the number of fringes inside the
  18-coherence-length window. Large cells, steep crossing and a narrow line make
  it slow. This cost was not measured.
- A complex or asymmetric spectrum is still not modelled.

## F3. Projecting sensor

### What changed

`CoherenceDetector::with_sensor(ProjectingSensor)` works in all three modes. It
is refused after the first deposit. `ProjectingSensor::expose` returns the plane
field with response, projection and obliquity applied, and without the analyzer.
Each beam's field passes through it before beams are summed. The incident index
comes from the scene, on the side the beam arrives from.

| Reading | Meaning with a sensor |
|---|---|
| `energy_map()`, `stokes_map()` | exposure in front of the analyzers |
| `signal_map()` | what each cell reads behind its own analyzer, `Tr(J C J†)` |
| `channel(&analyzer)` | every cell behind another analyzer |
| `ledger()` | a `CoherenceLedger`; `None` without a sensor |

`SensorMap` and the detector share one check of the detector surface, so they
refuse the same surfaces: everything but a plain planar absorber.

**Axes.** The sensor reads in the detector's own `(x, y)` from both sides. For
normal arrival along local `+z` this equals the rotated frame used without a
sensor. For arrival along `−z` the rotated frame is `(x, −y)`, so S₂ and S₃ have
the opposite sign.

**Ledger.** Coherent cell energy is not the sum of beam powers, so one entry is
added to those of `SensorMap`:

```text
incident + interference = response loss + projected away + obliquity loss
                        + analyzer loss + outside + recorded
```

- Response, projection, obliquity and the part outside the map are booked per
  beam, as powers.
- `interference` is the energy that all cross terms add to the cells, in front of
  the analyzers. It is negative where interference is mostly destructive.
- `analyzer_loss` and `recorded` are read from the summed cells, with
  interference included.
- The axial fields of several beams also interfere. A flat sensor does not read
  them, and this is not booked.

### Checks

| Check | Result |
|---|---|
| Without a sensor, against the F2 build: digests of energy and Stokes maps, three modes, parallel and crossing beams | bit-identical |
| Normal incidence, tilted detector, from both sides, three modes; S₂ and S₃ flipped from behind | 1.1e-16 (limit 1e-13) |
| Fringe contrast and mean signal for 0° to 80°, bare and into n = 1.5, s and p | 9.7e-15 from the closed form |
| Separate footprints: coherent modes against the incoherent projection | 2.8e-17 |
| Ledger closure, all losses present, three modes, three grids | 2.2e-16 (limit 1e-12) |
| `interference` against coherent less incoherent map | below 1e-12, same test |
| Mosaic of six analyzers against single analyzers, cell by cell | bit-identical |
| `signal_map` against `Tr(J C J†)` written out | below 1e-14 |

Contrast of one beam at normal incidence and one at angle θ, with equal
irradiance on the detector:

| θ | p, no sensor | p, bare sensor | p, into n = 1.5 | s, bare sensor |
|---|---|---|---|---|
| 0° | 1.000 | 1.000000 | 1.000000 | 1.000 |
| 30° | 1.000 | 0.989743 | 0.998687 | 1.000 |
| 50° | 1.000 | 0.909706 | 0.991308 | 1.000 |
| 70° | 1.000 | 0.612403 | 0.969434 | 1.000 |
| 80° | 1.000 | 0.337131 | 0.926167 | 1.000 |

The bare p column is `2 cos θ / (1 + cos² θ)`.

### Limits

- **Two p beams at ±θ keep full contrast.** Both in-plane fields shrink alike, so
  only the signal falls, by `cos² θ`. The projection lowers contrast only when the
  two incidence angles differ. This is tested.
- **s contrast is independent of angle for the bare sensor only.** With an
  interface, `T_s` changes with angle, and the contrast follows it.
- **Without a sensor, beams from opposite sides are summed in different axes.**
  Their y components then interfere with the wrong sign. This was so before and
  is now documented. With a sensor it is right, and tested.
- The limits of `ProjectingSensor` still apply: one flat normal, no response
  inversion, no demosaicing, no noise.
- The time a sensor adds was not measured.

## Commands and results

| Command | Result |
|---|---|
| `cargo fmt --all --check` | clean |
| `cargo clippy --workspace --all-targets -- -D warnings` | clean |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | clean |
| `cargo check -p taffeta-py` | passes |
| `cd viewer && cargo check --workspace` | passes |
| Tests of `taffeta-waveguide` and `taffeta`, doctests included, debug build | 554 passed, 0 failed, 56 ignored |

The test binaries were run four at a time instead of through one `cargo test`
call, to save time. The ignored tests were not run, except the timing and the
digest named above. The timing is ignored because it must run alone. The digest
is ignored because it only prints values to compare two builds. The rest of the
workspace's tests were not run.

## Proposed amendments

- **`followup-plan-0.2.x.md`:** mark F1, F2 and F3 as done and link this report.
  In F3, say that p contrast falls when the incidence angles differ, not for a
  symmetric pair.
- **`implementation-0.2.0-worker-followups.md`, A1:** remove "Spatial integration"
  and "Scale" as open points, and the open sensor point under "Detector
  coverage". In A2, polygon beams and coherent sums are now covered by
  `CoherenceDetector::with_sensor`.
- **`results.md`:** in the coherence and sensor rows of §6 and the D1/D2 row,
  replace "not yet wired into `CoherenceDetector`" and add the checks above. Take
  the timings from a run on a quiet machine.
- **`d2-coherence-report.md`:** note that this report replaces §3 points 1, 3
  (sensor part) and 6. **`d1-sensor-report.md`:** the same for §4 points 1 and 2.
- **F6 group 2:** the Python bindings should also cover
  `accumulate_complete_group`, `with_sensor`, `signal_map`, `channel` and
  `CoherenceLedger`.
- **F7:** add the partially coherent cost at many fringes per cell, and the
  sensor's cost on the coherence detector.
