# Taffeta 0.2.x follow-up plan (drafted 2026-12-24)

Status: approved by the owner on 2026-12-24, see [Decisions](#decisions). Waves 1
to 3, F11 and F12 of Wave 4, and the five topics of Wave 5 are implemented and merged
into `dev`. F10 is on hold. PGO on Linux and the timings of Wave 5 remain. Everything
still open, from every wave, is in the [list of open items](open-items.md).

| Done | Report |
|---|---|
| F1, F2, F3 | [coherent detector](coherent-detector-report.md) |
| F4 | [Rust CI](rust-ci-report.md) |
| F5 a–e | [small items](followup-small-items-report.md) |
| F6 group 1 | [Python tolerancing](t5-python-tolerancing-report.md) |
| F6 groups 2 and 3 | [Python detectors and coatings](f6-python-detectors-coatings-report.md) |
| F6 groups 4, 5 and 6 | [Python ghosts, footprints and assemblies](f6-python-ghosts-assemblies-report.md) |
| F6 group 7 | [Python Format 1 documents](f6-python-format1-report.md) |
| F8 | [inverse tolerancing](t6-inverse-tolerancing-report.md) |
| F9 | [export crate](a8-export-report.md), [STEP and separate STL files](step-export-report.md) |
| Hero ray seeds; F7 without PGO on Linux | [hero seeds and F7 benches](f7-measurements-report.md) |
| F11 | [wide BVH and tube raster](wide-bvh-report.md) |
| F12, and ghosts through mirrors and gratings (Wave 5) | [ghost analysis](ghost-analysis-report.md) |
| Wave 5: hero cutoff and width | [cutoff and width](hero-cutoff-and-width-report.md) |
| Wave 5: curved sensors | [curved sensors](curved-sensor-report.md) |
| Wave 5: mounting errors | [mounting errors](mounting-tolerances-report.md) |
| Wave 5: laser gain | [laser gain](laser-gain-report.md) |
| Glass absorption as an option | [glass absorption](bulk-absorption-report.md) |

This plan turns the [worker follow-up register](implementation-0.2.0-worker-followups.md),
the worker reports behind it and the open rows of
[results §6](results.md#6-open-targets) into work items. It was written against
`dev` at `d12509e4`. Every open point is either an item below or listed in
[Not planned](#not-planned) with what would bring it back.

The [rules for every item](implementation-plan-0.2.0.md#rules-for-every-item-unchanged)
still apply: new behaviour is opt-in, the full gate runs, and each item ends with
a report and a `results.md` amendment. Versions stay at 0.2.x. The parabolic
form-power rule stays the default. Nothing is published without the owner's
explicit go-ahead.

Sizes: **S** is a change in one place, **M** one module with its tests, **L**
several modules or a new crate.

## Overview

| Item | What | Size | Needs | Wave |
|---|---|---|---|---|
| [F1](#f1-coherent-detector-speed) | Coherent detector: stop recomputing the whole map | M | — | 1 |
| [F2](#f2-exact-interference-of-crossing-beams) | Coherent detector: exact interference of crossing beams | M | F1 | 1 |
| [F3](#f3-projecting-sensor-on-the-coherent-detector) | Coherent detector: projecting sensor | M | F1 | 1 |
| [F4](#f4-rust-tests-on-linux-and-macos) | Rust tests on Linux and macOS | S | — | 1 |
| [F5](#f5-small-corrections-and-missing-checks) | Small corrections and missing checks | S each | — | 1 |
| [F6](#f6-python-bindings) | Python bindings for the 0.2.0 features | L | F1–F3 for the detector | 2 |
| [F7](#f7-missing-measurements) | Missing timings | S each | F1 for the detector | 2 |
| [F8](#f8-inverse-tolerancing-t6) | T6 inverse tolerancing | M | — | 3 |
| [F9](#f9-taffeta-export-a8) | A8 export crate | L | — | 3 |
| [F10](#f10-drawing-sheet-t7b) | T7b ISO 10110 drawing sheet | M | F9 step X2 | 4 |
| [F11](#f11-speed-experiments-b4-and-b5) | B4 and B5 speed experiments | M each | F7 | 4 |
| [F12](#f12-ghost-analysis-extensions) | Ghost analysis extensions | M | — | 4 |
| [R](#r-repository-and-release) | Repository and release | S | owner | any time |

## Wave 1: coherent detector, CI and corrections

F1, F2 and F3 all change `crates/taffeta-waveguide/src/beam/coherence.rs`, so one
person does them, in this order.

### F1. Coherent detector speed

- **Problem.** Each coherent or partially coherent `accumulate` call clears the
  map and recomputes it from every beam kept so far. The work repeats for each
  extra source point, wavelength and polarization state.
- **Change.** Keep the 2×2 coherency matrix per cell. A call adds only the new
  beams' own power and their interference with beams of the same key. The API
  stays as it is, and `energy_map()` is always current. Keep `Incoherent` mode on
  its present code.
- **Memory.** Different source points, wavelengths and polarization states have
  different keys, so a finished group is never needed again. The keys come from
  the caller, though, and several calls may share one, so the detector cannot tell
  when a group is finished. Dropping beams when the key changes would silently
  lose interference. Add a call that takes a complete group at once, adds it and
  keeps no beams. Reusing the key of a completed group is an error.
- **Done when**
  - maps agree with the present code to `1e-12` relative, for one and for many
    calls. The order of additions changes, so bit identity is not promised for
    the coherent modes;
  - `Incoherent` stays bit-identical to `cell_map`;
  - time and memory are measured for 1, 16 and 128 source points, before and
    after, and memory stays flat over source points with the complete-group call.

### F2. Exact interference of crossing beams

- **Problem.** The phase difference is read once, at the centroid of each
  overlap. That is exact for parallel beams only. When several fringes fall in
  one cell, the present result is wrong, not just coarse.
- **Change.** The path difference is linear across the overlap.
  - *Coherent:* use the closed-form integral of a linear phase over a polygon,
    with a series where the phase gradient is close to zero.
  - *Partially coherent:* the Gaussian weight makes it a one-dimensional integral
    along the phase gradient, piecewise linear in chord length. Integrate each
    piece with Gauss–Legendre, with the number of panels set by the phase and the
    coherence length.
- **Done when**
  - two crossing beams match the analytic cell average to `1e-12` relative to the
    incoherent energy, from far below one fringe per cell to 100 fringes per cell;
  - the error is swept across the switch between series and closed form, at least
    from 1e-7 to 1 fringe per cell and densely from 1e-5 to 1e-2, with no loss of
    accuracy in between. The closed form cancels in that band, not only at zero;
  - polygons with holes are covered;
  - parallel beams keep today's result to `1e-12`;
  - total energy does not depend on the cell size beyond `1e-12`.

### F3. Projecting sensor on the coherent detector

- **Problem.** Fields are rotated into the detector plane, not projected onto it.
  For p-polarized light this gives the wrong fringe contrast when the two beams
  arrive at different incidence angles. A symmetric pair keeps full contrast and
  only loses signal.
- **Change.** An optional `ProjectingSensor` on `CoherenceDetector`.
  `ProjectingSensor::expose` already returns the projected field. Three points
  need care:
  - projection, response and the square root of the obliquity power factor are
    applied to each beam's field *before* it enters the coherency matrix. The
    incidence angles are lost once beams are summed;
  - an analyzer mosaic differs from cell to cell. Keep the coherency matrix in
    front of the analyzer and apply the analyzer when reading a cell;
  - projected power is lost power. Carry the same ledger as `SensorMap`.
- **Done when**
  - without a sensor every map is unchanged, bit for bit;
  - at normal incidence the sensor changes nothing, to `1e-13`;
  - p-polarized fringe contrast against crossing angle matches the closed form,
    and s-polarized contrast stays independent of angle;
  - with beams that do not overlap, the result equals the incoherent projection;
  - the ledger closes to `1e-12`.

### F4. Rust tests on Linux and macOS

- **Problem.** The only workflow builds Python wheels, on manual start or on a
  `py-v*` tag. The Rust tests have run on Windows only.
- **Change.** A workflow for pushes and pull requests on `dev` and `main`:
  - formatting, clippy, strict rustdoc, the `taffeta-py` check and the viewer
    check once, on Linux;
  - `cargo test --workspace` on Linux x86-64, macOS arm64 and Windows, as
    parallel jobs. macOS arm64 also covers the portable SIMD path;
  - a build with the declared minimum Rust version, 1.88.

  No publishing and no tokens.
- **Done when** all jobs pass on `dev`: reached 2026-12-24 on `3840a97f`. A platform difference is examined first. A
  tolerance is widened only with a stated reason.

### F5. Small corrections and missing checks

These are independent and suit Sonnet workers. Each result is reviewed before
it lands.

| | Task | Done when |
|---|---|---|
| a | **Shared random seed.** With `Sequence::Pseudo`, the source draws point *i* from `stream_seed(seed, i)`, and roulette derives ray *i*'s stream with the same formula. One seed for both therefore gives both the same numbers. Found by reading the code, not yet reproduced. | `Sequence::Pseudo` has its own salt; a test shows the overlap before and none after; Sobol and roulette are unchanged bit for bit; every other caller of `stream_seed` is checked for a missing salt; documented numbers that move are listed |
| b | **Absorbing sensor.** Test `ProjectingSensor` with a complex index | matches an independent complex Fresnel calculation to `1e-12`, and the ledger closes |
| c | **Hero report.** It still says ray differentials are refused on hero traces, in two places | both marked as replaced by C1. The register and the C1 report no longer name the L4 report, which does not say this |
| d | **Facet-array timings.** The coating-side report says §17.4–§17.9 of the milestone report were measured before the coupler fix | each number is found in `results.md` and either already repeated, marked as old, or added to F7 |
| e | **G2 verdict.** `results.md` leaves open which deterministic run the roulette comparison uses, giving 7× or 2.6× | one reference is named, with the reason |

Found during F5:

- **Hero ray seeds, done in Wave 2.** Ray *i* of base seed `s` has the same stream as ray *i − 1*
  of base seed `s + 0x9E37_79B9_7F4A_7C15`. No caller in the repository uses such
  a pair. The seeds now come from `Rng::stream_seed(base, i)`. No documented figure
  moved.

## Wave 2: Python and measurements

### F6. Python bindings

All groups are done. The owner asked for group 7 on 2026-12-24. Order by use:

1. **Tolerancing (T5), done:** `ToleranceModel`, its findings, options including
   `PowerRule`, compensators, sensitivity, `MonteCarlo`, yields and intervals.
   The files are separate from Wave 1, so this can start early.
2. **Detectors, done:** `CoherenceDetector` with `accumulate_complete_group`,
   `with_sensor`, `signal_map`, `channel` and `CoherenceLedger`; `CoherenceMode`,
   the phase trace, `ProjectingSensor`, `Analyzer` and `SensorMap`.
3. **Coatings and prisms, done:** `MetalMirror`, `optimize_phase_coating`, roof and
   reflector coatings, the prism pupil bridge and `JonesPupil`.
4. **Ghosts, done:** `GhostAnalysis`, `GhostScreen` and `GhostOptions`.
5. **Hero footprints, done:** `detector_footprints` and
   `irradiance_map_hero_differentials`.
6. **Assemblies, done:** `AssemblyBuilder`.
7. **Documents, done:** read, edit, check, build and write Format 1 in general, and
   export a system to it.

**Done when**, for each group: arrays come back as NumPy, long runs release the
GIL, Python results equal Rust results, stubs pass `mypy --strict` and
`stubtest`, and one example and a changelog entry are included.

All groups touch `lib.rs`, the stubs and the changelog. Work on them one after
another, or let one person do the merging.

### F7. Missing measurements

On a quiet machine, three runs, median and spread. The benches exist and
`python scripts/f7-bench.py` runs them. The quiet run was made on 2026-12-24.
The PGO comparison on Windows followed on the same day: about +10 % on the slab on
one thread, and little or nothing on all threads. PGO stays opt-in. The two long
sweeps finished on 2026-12-25. PGO on Linux remains and needs CI.

| Measurement | Why |
|---|---|
| Hero N = 2, 4, 8 on a real waveguide scene | the free-space scene still varies by more than 10 % and is dominated by fixed cost |
| Differentials on a curved plate, on against off | the present bench reads 0.88–0.90× and does not isolate the cost |
| Jones pupil bridge and ridge mask | never timed |
| Ghost screen with coated surfaces | 55 coating queries for ten surfaces, never timed |
| `ProjectingSensor` against the ordinary eyebox, and on the coherent detector | never timed |
| Coherent detector, 1, 16 and 128 source points | measured on a busy machine only |
| Partially coherent detector at many fringes per cell | never timed |
| Facet arrays: milestone report §17.4, §17.5 and §17.9 | measured before the coupler fix of 2026-12-17 |
| `k3_b1_table` and `k3_uniformity_calibration_sweep` | their pseudo-random figures moved with the seed fix; each takes over ten minutes |
| O1 when direction or bin changes with every hit | tested for correctness, not timed |
| PGO wheel: several workloads, all threads, and Linux | the +10.3 % is one workload on one thread on Windows |

Found while measuring:

- **Energy cutoff on hero traces, done.** `TraceConfig::with_relative_cutoff` measures the
  cutoff against the launch weight of each wavelength. The default stays absolute
  ([report](hero-cutoff-and-width-report.md)). `energy_cutoff` is an absolute weight, and a
  split child carries about 1/N of its bundle's. In the N-BK7 cascade with 8192
  bundles, a cutoff of 1e-6 dropped 0.8 % of the input at N = 4 and 13 % at N = 8,
  where Y came out 38 % low. The ledger shows the loss in `cutoff`. Document it, or
  offer a cutoff relative to the launch weight as an opt-in. The hero report's two
  cascade comparisons, taken at 1e-6, are not affected: their runs of 1024 bundles
  drop nothing, and their reference map drops 0.04 % of the input with Y unchanged to
  1e-6. The entry-prism comparison was not checked. Size S.
- **Facet-array answers, closed.** The seeded columns of milestone report §17.4, §17.5 and
  §17.9 differ from today's: 40 facets now need 95 batches for 1 %, not 16. The
  coupler fix lies between the two and is the likely cause, but this was not
  isolated. The quiet run keeps the verdict: at 40 facets the exact trace is 2.1 times
  cheaper than the draw at 1 %. The one-batch crossover table is not to be used.
- **Films at many angles, built; the timing is open.** A sensor with a film costs 28 times
  the Stokes eyebox on a 30° cone, because each new angle is solved. A `CoatingLut` does
  not fit a sensor lit from behind or an absorbing one, so `EntranceLut` was added. It is
  checked to 4.1e-5 of the incident power and recommended in the docs
  ([report](curved-sensor-report.md), section 1). The bench group `sensor` has variants for
  it and for a curved `SensorMap`; they have not been run.
- **Hero width, counted; the profile is open.** On a coated cascade the time grows in step
  with N, so wider bundles save almost no time per wavelength. While whole, a bundle shares
  its scene searches and repeats media, interaction and coating work per wavelength. After a
  split it shares nothing. Possible changes are ranked in the
  [report](hero-cutoff-and-width-report.md), section 5. Profile before any change. Size S.

Found while binding Format 1, approved by the owner and done on 2026-12-24:

- **Exact floats from text.** The workspace declares `float_roundtrip` for
  `serde_json`. Before, `navette` happened to switch it on.
- **Exported model glass.** It keeps its stated `nd` and `Vd`. Over all 1974 lenses an
  exported and re-read system now agrees to 1e-12, from 2.8e-9 before.
- **Assembly checks.** `validate_assembly_with` includes the errors of the parts,
  under `instances[i].component`.
- **Baffle example.** It is valid.

## Wave 3: larger features

F8 and F9 are independent and can run in parallel.

### F8. Inverse tolerancing (T6)

Design: [plan, T6](plan-2026-12.md#order-t1-to-t5). From a target and a yield to a
tolerance budget.

Implemented 2026-12-24, see the [report](t6-inverse-tolerancing-report.md).

- First pass: predict the yield from the sensitivities, along one fixed path of
  standard drawing values. Second pass: confirm with Monte Carlo and move along the
  path until the yield holds. The next step is the one with the best gain for its
  cost, in an order that does not depend on the target. Tightening the largest
  contributor, as first planned, could make a looser target tighter somewhere.
- Output: a Format 1 tolerance block.
- **Done when** a Cooke budget reaches its target yield in an independent run with
  another seed, a looser target never gives a tighter budget, and an unreachable
  target is reported as such. All three hold.
- **Provisional until the owner supplies data, and configurable:** the default cost weights (all 1) and the default
  tightest values are choices of the implementation, not shop data. Three
  glass steps are ISO 12123 values from secondary sources. Neither ISO 12123 nor
  ISO 10110-11 has been read.

### F9. `taffeta-export` (A8)

Design: [plan, export](plan-2026-12.md#export-glb-first-2-d-layout-and-cad-step-later-added-2026-12-13).

Implemented 2026-12-24, see the [report](a8-export-report.md). F10 can start from
its `Layout` and `svg::to_svg`.

- **X1:** move the tessellation out of the viewer, then write GLB.
- **X2:** 2-D SVG layout, then PNG, PDF and DXF. F10 needs this step.
- **X3:** STL. STEP stays later.
- **Done when** GLB passes the Khronos validator, arc radii in SVG and DXF equal
  the prescription, the tessellation error is bounded and tested, and the viewer's
  dependencies stay out of the engine build. All hold. The error bound is checked
  at samples, not proven between them.
- **Open:**
  - PNG and PDF stay out of the default wheel, decided by the owner on 2026-12-24. Both
    add 1.65 MB. A call without them raises an error that says how to build them in.
  - A cement layer that a document states as its own medium is named "Cement" and left
    out of the STL. It is a layer of at most 0.1 mm between two lenses.
  - `data/lenses/microscope/stereo-microscope-objective-200-mm-na-0-12-kurata-1998.json`
    states a stop of 25 mm semi-diameter on a radius of 21.0069 mm. The right value
    has to come from the source.
  - The owner opened the DXF, STL and glTF files in a CAD program. What came of it is in
    the [STEP report](step-export-report.md).

## Wave 4: drawing sheet and experiments

### F10. Drawing sheet (T7b)

**On hold** until the owner supplies the text of ISO 10110 and ISO 12123. The
[scope of the first version](f10-drawing-sheet-scope.md) replaces the doublet example
below with a spherical and an aspheric singlet.

One ISO 10110 sheet per element, from the same `ToleranceModel` that drives the
Monte Carlo. **Done when** codes 0/ to 6/ appear with the document's values and
units, and a doublet example is in `docs/`. The wording of the standard has to be
checked against a real copy, see [decision 4](#decisions).

### F11. Speed experiments (B4 and B5)

- **B4, wide BVH ordered by entry distance.** Go only if it does not lose on the
  43-surface cascade and keeps the gain above about 250 surfaces. Otherwise record
  a no-go. **Go, 2026-12-24:** `WideBvh`; 0.94, 1.02 and 1.26× on the cascade in three runs and
  1.1–1.4× on the slabs with 32 threads, 1.2× and 1.6–1.8× with one.
- **B5, fused tube-map raster.** Single-threaded cost under 10 % of trace time,
  from 15.6 %, with maps unchanged to round-off. **Met, 2026-12-24:** 9.5 % for the
  plain map, bit-identical; 38 % with the uncertainty estimate, from 45 %.

Both are in the [F11 report](wide-bvh-report.md). `WideBvh` is the default search from
six surfaces up, by the owner's decision after a test on small scenes.

### F12. Ghost analysis extensions

Done on 2026-12-25, with the fourth order as an option
([report](ghost-analysis-report.md#extensions-2026-12-25-f12)). All 18 ghosts of two
lenses agree with Optiland to 2.1e-11 mm and 3.1e-13 in polarized power.

- Compare with a published or independent result. Optiland is the first
  candidate, because the one published table found lacks its prescription.
- Polarized reflectances, for polarized laser sources at steep angles.
- Rays outside the entrance pupil that the stop blocks on the direct path.
- Fourth order, opt-in, only if a design needs it.

Systems with mirrors, tilts, gratings, thin lenses and gradient media followed on the same
day with `RouteAnalysis` ([report](ghost-analysis-report.md#mirrors-and-gratings-2026-12-25)).
Open: its timing. The launch in `aiming.rs`, which lost rim rays on a first surface that is
concave to the object and more than 1 mm deep, is fixed for every analysis (`40ef41b6`).

## R. Repository and release

| | Task | State |
|---|---|---|
| R1 | Bring `main` up to `v0.2.0` | done 2026-12-24, fast-forward |
| R2 | Remove finished workspaces: `form-power-normal`, `p3-oracle`, `p3-shared-face`, `taffeta-020-handoff` and the four `wave3-*` | done 2026-12-24; all eight were clean, without stashes and fully merged. Their branches are kept |
| R3 | Publish to PyPI | not before F4 is green, the wheel workflow passes and F6 groups 1 and 2 are in. Needs the owner's go-ahead at that point |

## Order and file ownership

| Wave | In parallel | Owns |
|---|---|---|
| 1 | F1 → F2 → F3 | `beam/coherence.rs`, `sensor.rs` |
| | F4 | `.github/workflows/` |
| | F5 a–e | `rng.rs` and `source.rs` (a), sensor tests (b), docs (c–e) |
| 2 | F6 group 1 can start in Wave 1 | `taffeta-py` |
| | F7 | benches and tests only; timings run alone |
| 3 | F8, F9 | `tolerance/`; the new crate and `viewer/` |
| 4 | F10, F11, F12 | sheet code; `scene`/BVH and irradiance; `analysis/ghost.rs` |

Opus 5.6 workers take the hard items (F1–F3, F6 group 1), Sonnet 5.6 workers the
simpler ones (F4, F5). The coordinator reviews and merges.

## Decisions

The owner, 2026-12-24:

1. **Wave 1** starts as written. F6 group 1 may start early.
2. **Shared seed (F5a):** fixed on the source side, with a salt for
   `Sequence::Pseudo`. Sobol and roulette stay unchanged. The tolerance Monte
   Carlo also uses `Sequence::Pseudo` past 32 dimensions, so its numbers for a
   given seed move there too.
3. **R1 and R2:** approved, after a check of each workspace.
4. **ISO 10110-5:** not urgent before Wave 4. Until a copy is available, the
   form-power rules are named by their geometry and neither is called the
   standard's.
5. **PyPI:** not before Wave 2, see R3.

## Not planned

The [list of open items](open-items.md) collects these and the open points of all reports.

These are limits of the present models, not defects. Each needs the reason in the
right column to become work.

| Area | Left out | Reopen when |
|---|---|---|
| Coherence | merged and stochastic traces | a coherent source needs a scene that unmerged beams cannot handle |
| | tabulated or asymmetric spectra, own coherence functions | a measured laser or LED spectrum is to be used |
| Sensor | coherent sums on a curved sensor | a design needs interference on a curved surface |
| | demosaicing, response inversion | a real camera is to be compared |
| | microlenses, crosstalk, quantum efficiency, noise | same |
| Pupil | spatially varying magnification in the prism bridge | a prism sits in a converging beam |
| Coatings | film indices from deposition data, protected metal mirrors, other bands | measured data or a real mirror specification exists |
| | combined real roof coating and metal reflector | an order for such a prism; cheap to test |
| Prisms | partial or concave joints, collision checks, automatic placement | a part needs them |
| | erectors moved to `AssemblyBuilder` | the builder gains air gaps; the oracle passes as they are |
| | tunnelling through thin air gaps between solids | a cube or prism with a gap near one wavelength |
| | P4 concave solids, sequential wedge presets | a real part |
| Tolerancing | paraxial aiming that follows a decentered stop; real aiming does | a design with the stop on a decentered lens |
| | errors of the image sensor | a camera is toleranced |
| | sourced standard values and costs for mounts | the owner has workshop data |
| | slope and wavefront callouts, lot variation, ISO 10110-11 defaults, other test areas, seating datum | a drawing uses them; each gives a finding today |
| | radius and power on toroidal and freeform shapes | a design with such a surface |
| | power rule for aspheres measured along the normal | after decision 4 |
| | miss-cull for `SagDelta`, the 2.8e-9 mm stop-tilt difference to Optiland | form errors limit the run time; the difference grows |
| Ghosts | surfaces that both transmit and reflect as intended (pancake lenses, beam splitters) | a system with them |
| | damage thresholds | material data is available |
| Speed | PGO for Linux arm64 and macOS wheels | native training machines are available |
| | cloud-in-cell Stokes deposit, M1b for reflective arrays | it becomes the bottleneck |
| Bulk absorption | built as an option for every tracer, see the [report](bulk-absorption-report.md). A re-weighting table keeps the absorption it was traced with | a design study that varies the glass or its thickness without a new trace |
| | `fresnel::power` drops the extinction coefficient of the first medium; 2.5e-11 at `k = 3e-6` | an absorbing first medium |
| Laser gain | saturation in the non-sequential tracer, a document's scenario in a scene | a pumped scene that needs them |
| | timing of the passive traces against `ff8eed8f` (commands in the report, section 9) | the machine is quiet |
| Other | small ideas from the Opossum review | the owner schedules them |
