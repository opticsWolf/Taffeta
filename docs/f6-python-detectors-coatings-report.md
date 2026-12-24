# F6 Python detectors, coatings and prisms report (0.2.x, F6 groups 2 and 3)

- Date: 2026-12-24
- Base commit: `45187527`
- Commits: `e2265bb5` (group 2), `4a0b897d` (group 3)
- Scope: `docs/followup-plan-0.2.x.md`, F6 groups 2 and 3. Bindings only. No
  engine crate was changed, and no accessor had to be added to one.

## 1. Result

Python can add beams as fields on a detector, model a flat sensor with analyzers,
design a phase coating, put it on a prism, and get the PSF and MTF of the
polarized pupil behind that prism.

- 21,697 floats equal Rust bit for bit: 4935 in group 2 and 16,762 in group 3.
- The example of group 3 gives the numbers of the P2 reports: tangential MTF
  0.4562 for the bare roof pentaprism and 0.7500 for the coated one, with PSF peaks
  of 0.7080 and 0.9168.
- **Two additions were needed that the task did not name.** Python could not set
  the relative phase of two launches, and it could not place a detector behind a
  prism whose beam leaves sideways. See section 3.

## 2. API

### Group 2, detectors

| Python | Rust |
|---|---|
| `BeamTracer.trace_field_with_phase(scene, launch)`, `PhasedBeamResult` | the same |
| `CoherenceMode`, `CoherenceDetector`, `CoherenceLedger` | the same |
| `ProjectingSensor`, `Obliquity`, `Analyzer`, `SensorLedger` | the same |
| `SensorResponse(coating, medium)`, `.uncoated(medium)` | `SensorResponse::new`, the second with `FresnelCoating` |
| `SensorMap(detector, grid, sensor, sub_bin)` | `SensorMap::new`, `with_sub_bin` |
| `recover_linear_stokes`, `recover_stokes` | the same, over the last axis of an array |
| `gaussian_coherence_length_mm`, `gaussian_coherence_weight` | the same |

### Group 3, coatings and prisms

| Python | Rust |
|---|---|
| `MetalMirror.silver()`, `.aluminum()`, `index`, `sample` | `MetalMirror`, `index`, `try_response` |
| `optimize_phase_coating(layers, registry, *, ...)`, `PhaseLayer`, `PhaseCoatingDesign` | the same; the arguments are the fields of `PhaseCoatingSpec` |
| `RoofCoating`, `RoofPrismBuilder`, `amici_roof_with_coating` | the same |
| `WallBehaviour.coated_mirror(coating, side)` | `WallBehaviour::CoatedMirror` |
| `RidgeMask`, `PrismPupilSpec`, `trace_prism_pupil`, `PrismPupil` | the same |
| `JonesPupil(fields, wavelength_nm, bandwidth)` | `JonesPupil::new` |
| `DiffractionPsf.from_jones_pupil`, `Mtf.diffraction_jones` | the same |

Maps have the shape `(bins_y, bins_x)`, as the eyebox maps do, and a Stokes map has
a last axis of 4. Pupil arrays have the shape `(size, size)`, with rows along the
launch plane's y.

## 3. Choices

- **An iterable is read before the deposit.** `accumulate_complete_group` takes any
  iterable. It collects all results first, so the whole group is in memory. If the
  iterable raises, the detector is unchanged.
- **A reused key** is a `WaveguideError` with the Rust message. The source point and
  polarization tags have no default, because a forgotten tag would let independent
  light interfere.
- **`SensorMap.accumulate` is all or nothing.** It works on a copy, so a batch that
  fails leaves the map unchanged.
- **`BeamLaunch.with_field(field)` is new.** `with_jones` depends on the first
  surface, so it cannot give two crossing beams a known relative phase.
- **`Detector.at(name, origin_mm, ...)` is new.** The constructor can only place a
  detector on the z axis. An Amici or a pentaprism beam leaves along `-x`.
- **Blocked pupil samples.** Rust gives `None`. In the arrays the Jones matrix and
  the ridge amplitude are 0 there, and the path difference is NaN.
  `PrismPupil.transmits()` is the mask.
- **A missed reflectance floor is not an error**, as in Rust. The docstring and the
  README say to compare it.
- **A metal is accepted wherever a coating may be opaque**, so also by
  `CoatingDesign.set` and `SensorResponse`. The message for a wrong type now names
  `MetalMirror` as well.
- **A `CoatingLut` belongs to its media.** The named Amici prisms use an N-BK7
  without dispersion. A table built for the catalogue's N-BK7 falls back to the
  exact solve there. The README says so.

## 4. Checks

| Check | Measured |
|---|---|
| Phase trace equal to Rust | 345 floats |
| Three coherence modes on overlapping replicas | 3531 floats |
| Three modes, crossing beams, coated sensor with a mosaic | 348 floats |
| Two sensor maps, one on a tilted detector | 654 floats |
| Analyzers, Stokes recovery, coherence functions | 57 floats |
| Metals and phase design equal to Rust | 53 floats |
| Amici roof with five treatments: Jones matrices, paths, ridge, PSF, MTF | 9785 floats |
| Roof pentaprism with a table and a metal; flat pentaprism with two metals | 5871 floats |
| Jones pupil from an array | 1053 floats |
| Contrast loss of crossing p-polarized beams against `2 cos θ / (1 + cos² θ)` | within 1e-9 |
| Other thread during a 0.61 s deposit | 175 ticks in its middle half |
| Other thread during a 0.39 s phase design | 148 ticks in its middle half |
| `mypy --strict tests` | clean, 22 files |
| `mypy --strict` on both examples | only the missing `matplotlib` |
| `stubtest` against the base wheel | the same kinds of complaint; 825 against 710 |

- **How equality is shown.** `crates/taffeta/examples/python_reference_detectors.rs`
  prints the numbers as JSON, one group per argument. The tests run it with `cargo`
  at test time and compare with `==`. Without `cargo` those tests are skipped.
- **`stubtest`.** The new complaints come from 19 new classes and their
  constructors. Every wrapped class already causes the same ones.

## 5. Changes to existing files of the crate

- `reweight.rs`: `BeamLaunch.with_field`, `BeamTracer.trace_field_with_phase`, and
  one shared function that reads a coating argument.
- `waveguide.rs`: `Detector.at`, `Detector.origin_mm`,
  `WallBehaviour.coated_mirror`, and access to wrapped values.
- `analysis.rs`: the two constructors that read a `JonesPupil`.
- `coatings.rs` and `prism.rs`: access to wrapped values.

In the shared files (`lib.rs`, `__init__.py`, the stub, `test_examples.py`, the
changelog and the README) each group is one block. A few single lines sit elsewhere:
the new methods of existing classes in the stub, and the example and `src/` rows of
the README.

## 6. Not bound

| Left out | Why |
|---|---|
| `ProjectingSensor::expose` | it needs a `Frame`, which has no Python type; `SensorMap` covers the use |
| The fields inside a `JonesPupil` | Rust keeps them private. `PrismPupil` gives every factor, and the docstring gives the formula |
| `amici_roof_in`, `roof_pentaprism_in`, `amici_roof_at` | `RoofPrismBuilder` builds the same prisms |
| Complex amplitudes of a coating | not in the existing `Coating` binding. `optimize_phase_coating` with fixed thicknesses gives the retardance of a finished stack |

A long run cannot be stopped with Ctrl-C until it returns, as elsewhere in the
package.

## 7. Commands

| Command | Result |
|---|---|
| `cargo fmt --all --check` | clean |
| `cargo clippy --workspace --all-targets -- -D warnings` | clean |
| `cargo check -p taffeta-py` | clean |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | clean |
| `cargo test -p taffeta -p taffeta-py --no-fail-fast` | 179 passed, 0 failed, 1 ignored |
| `pytest tests`, without the timing file | 187 passed, 34 of them new |
| `pytest tests/test_overhead.py`, first run | 1 failed, 2 passed |
| the same, alone, twice more | 2 passed, 1 skipped, both times |
| the same with the wheel of the base commit | 2 passed, 1 skipped |

Two results depended on the load of the machine:

- **`test_overhead.py`.** The first run failed the MTF comparison with a ratio of
  1.09 against a limit of 1.05. Both reruns passed it. This change does not touch
  the function it times. In the reruns the ray-trace comparison skipped itself,
  because every attempt overlapped other work. The base wheel does the same.
  Rerun the file on a quiet machine.
- **`test_tolerance.py::test_a_long_run_lets_other_threads_work`** is an existing
  test. It failed once with 4 ticks where it wants 5, while `cargo doc` ran beside
  it. It passed when the suite ran without the cargo jobs. The test is unchanged. It accepts runs
  as short as 0.2 s, which leaves little margin under load.

Built with maturin in a new virtual environment under `target/`, on Windows with
Python 3.13. Linux, macOS and Python 3.10 were not run. The viewer was not checked,
because no public Rust API changed. The plots of the two examples were not drawn,
because `matplotlib` is not installed there.

## 8. Proposed amendments

I did not edit these.

- **`docs/followup-plan-0.2.x.md`, F6:** mark groups 2 and 3 as done and link this
  report.
- **`docs/results.md`, §6:** the entry on D1 and D2 ends with "Neither has a Python
  binding." Both have one now.
- **`docs/results.md`:** add these rows.

| Quantity | Value | Tolerance | Test |
|---|---|---|---|
| Python detectors against Rust | 4935 floats | equal | `test_detectors.py`, the five `..._equal_rust` and `..._equals_rust` tests |
| Python prism coatings against Rust | 16,762 floats | equal | `test_prism_coatings.py`, the five `..._equal_rust` and `..._equals_rust` tests |
