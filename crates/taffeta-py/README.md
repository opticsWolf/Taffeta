# taffeta-py

Python bindings for Taffeta, built with [PyO3](https://pyo3.rs) and
[maturin](https://maturin.rs), released as their own wheel.

The layer is thin on purpose: it wraps the types the engine crates already
export and adds no physics. A sequential system built here is the
`taffeta_seq::SequentialSystem` the Rust tests pin, and a trace here is the same
`taffeta::seq::trace::trace` call, so the numbers agree because they are the same
numbers.

**Not on PyPI yet.** `pip install taffeta` does not work: the name is unclaimed
and nothing has been published. The wheels exist as CI artefacts (see
[CI](#ci)), and `pip install <wheel file>` from a checkout or a downloaded
artefact is how it is installed today.

## Install from a wheel

Download the `.whl` for the platform — from a `Python wheels` workflow run's
artefacts, or from `target/wheels/` after a local build — and install that file:

```sh
python -m pip install taffeta-0.2.1-cp310-abi3-win_amd64.whl
```

The file name carries the one platform it targets and its ABI: `cp310-abi3`
means the stable ABI, so that single wheel installs on **every CPython from 3.10
up** — 3.10, 3.11, 3.12, 3.13 — with no per-version build. `numpy>=1.21` comes
in as the one dependency.

| Platform | Wheel tag | Built on |
|---|---|---|
| Linux x86-64 | `manylinux_2_17_x86_64` | manylinux2014 container, glibc ≥ 2.17 |
| Linux aarch64 | `manylinux_2_17_aarch64` | manylinux2014 container, glibc ≥ 2.17 |
| macOS x86-64 and arm64 | `macosx_*_universal2` | one universal2 build for both |
| Windows x86-64 | `win_amd64` | MSVC |

`python -c "import taffeta; print(taffeta.__version__)"` prints `0.2.1`.

## Quick start

The Cooke triplet from the repository's presets, through the sequential engine:

```python
import taffeta

catalogue = taffeta.presets()
cooke = taffeta.cooke_triplet_50mm(catalogue).with_image_plane(43.5928, 20.0).resolve()

print(cooke.paraxial(587.5618).efl_mm)                 # 50.001386... mm
launcher = taffeta.Launcher(cooke, 587.5618).with_pupil_radius(5.0)
spot = taffeta.SpotDiagram.compute(
    launcher, taffeta.Field.on_axis(), taffeta.PupilPattern.hexapolar(6)
)
print(spot.rms_radius_mm, spot.geometric_radius_mm)    # 0.010743... 0.015937... mm
```

A waveguide plate and its eyebox, from the same package:

```python
import taffeta

plate = (
    taffeta.SlabBuilder(
        taffeta.Material.constant("glass", 1.8), taffeta.Material.constant("air", 1.0), 1.0
    )
    .size(12.0, 3.0)
    .region(taffeta.Face.bottom(), taffeta.GratingSpec(
        taffeta.Aperture.rectangular(0.5, 3.0).decentered(1.0, 0.0), 380e-6, 0.0, [(1, 1.0)]))
    .region(taffeta.Face.top(), taffeta.GratingSpec(
        taffeta.Aperture.rectangular(5.0, 3.0).decentered(7.0, 0.0), 380e-6, 0.0, [(-1, 0.3)]))
    .walls(taffeta.EdgeWalls.open())
    .build()
)
eye = plate.add_detector(taffeta.Detector("eye", 5.0, 5.0, 3.0, center_x_mm=7.0))

source = taffeta.SourceGrid((1.0, 0.0, -5.0), (0.0, 0.0, 1.0), [532.0])
batch = taffeta.Tracer(taffeta.TraceConfig.deterministic()).trace_source(plate, source)
print(batch.closes(1e-12), batch.total_delivered())    # True, 0.7599...

eyebox = taffeta.Eyebox.from_source(eye, source, 12, 3, 5.0, 3.0)
eyebox.accumulate(plate, batch)
print(eyebox.efficiency(0, 0), eyebox.map(0, 0).shape)  # 0.7599..., (3, 12)
```

A `.zmx` file through the importer, when you have one:

```python
imported = taffeta.load_zmx("cooke_triplet_f4_5.zmx", taffeta.presets())
print(imported.primary_wavelength_nm, imported.f_number)
print(imported.report)      # one line per approximation the import made
```

## Examples

Runnable scripts, no arguments, printing the numbers and plotting only if
matplotlib is installed (`pip install matplotlib`; without it they say they are
skipping the plot and carry on):

| Script | What it does |
|---|---|
| `examples/cooke_analysis.py` | Seidel sums, a 15-term Zernike fit, the spot radii at 0°, 14° and 20°, and the PSF and MTF of the Cooke triplet |
| `examples/waveguide_eyebox.py` | a 1-D pupil expander: its energy ledger, the eyebox map and uniformity, and the two polarization states' Stokes maps |
| `examples/coating_reflectance.py` | a quarter-wave MgF₂ anti-reflection film and a six-pair TiO₂/SiO₂ Bragg mirror, solved over angle and wavelength |
| `examples/facet_waveguide.py` | a reflective facet array: 40 tilted partial mirrors, one graded SiO₂ film each, its ledger, the out-coupled uniformity, the eyebox-aware draw against the exact trace, and the Stokes sums |
| `examples/sampled_eyebox.py` | a continuous Sobol source, one shared ray set binned into three eye windows, and every uniformity metric with its jackknife error bar |
| `examples/sampled_mtf.py` | the Cooke triplet's sampled MTF on and off axis with a bar per frequency, its agreement with the binned curve, and a ±0.004 target run |
| `examples/tolerance_yield.py` | a Cooke triplet with ISO 10110 tolerances: its findings, the sensitivity ranking, RSS against Monte Carlo, the yield with its interval, and the worst build rebuilt alone |
| `examples/tolerance_budget.py` | the reverse question: the tolerances the same triplet needs for a 90 % yield, their shares, and the new document run forward |
| `examples/coherent_detector.py` | fringes on a waveguide detector for a laser and an LED, the contrast that crossing p-polarized beams lose on a flat sensor, and a polarimetric camera with its power ledger |
| `examples/roof_coating_design.py` | a phase coating designed for a roof pentaprism, and its MTF and peak against a bare and an ideal roof, with metal reflectors and a ridge of finite width |
| `examples/prism_deviation.py` | the three classical prisms against their closed forms: the equilateral's minimum deviation, the right-angle prism's 90° turn by TIR, the Dove's parallel and inverted exit, and the ends' ledger |
| `examples/ghost_analysis.py` | the second-order ghosts of a Cooke triplet: the ranked screen, the traced ghosts and the findings |
| `examples/hero_footprints.py` | a white beam through a dispersive prism: per-wavelength footprints of a hero trace and the light-level map from them |
| `examples/beamsplitter_cube.py` | a cemented 50:50 cube built from two prisms and one coated joint, and where its light goes |
| `examples/format1_documents.py` | a cemented doublet read from its files, edited through a `dict`, checked, built and written back |
| `examples/export_system.py` | the same doublet as glTF for a viewer, a 2-D section for a drawing or a CAD program, and STL |

```sh
python crates/taffeta-py/examples/cooke_analysis.py
```

`tests/test_examples.py` runs every script as a subprocess, with the plotting
backend pinned, so they cannot rot.

## API reference

The reference is generated from the stubs rather than written twice: the wheel
ships `_taffeta.pyi`, `mypy --strict` checks it, and every docstring in it is
the one `help()` shows. A small script (`ast`, no dependency) turns it into one
Markdown page, sections from the stub's own banners.

```sh
python crates/taffeta-py/docs/render_api_reference.py            # writes docs/api/index.md
python crates/taffeta-py/docs/render_api_reference.py --stdout   # or print it
```

The page is generated, so it is not committed (`docs/api/` is ignored); the
script and this command are. It exits non-zero if a name in `__all__` is missing
from the stub, which is the one drift nobody would notice.

## Layout

| Path | What it is |
|---|---|
| `Cargo.toml` | the `cdylib` crate: `taffeta`, `pyo3` (abi3-py310), `numpy` |
| `pyproject.toml` | the maturin build: `python-source`, `module-name`, licence files |
| `src/` | the binding: `materials`, `sequential`, `analysis`, `import`, `waveguide`, `facets`, `prism`, `coatings`, `studies`, `tolerance`, `format1`, `detectors`, `phase_coatings`, `prism_pupil`, `export` |
| `python/taffeta/` | the package: `__init__.py`, `_taffeta.pyi` and `py.typed` |
| `tests/` | pytest, run against a built wheel |
| `examples/` | the example scripts, and the document one of them reads |
| `docs/render_api_reference.py` | the API reference generator |
| `CHANGELOG.md` | what 0.1.0, 0.2.0 and 0.2.1 carry |

`LICENSE` (MPL-2.0), `NOTICE.md` and `licenses/` are byte-identical copies of the
workspace's own, kept here because maturin refuses a `..` in a licence path and
the wheel has to carry them. They are refreshed with

```sh
cp ../../LICENSE ../../NOTICE.md .
cp ../../licenses/* licenses/
```

from this directory; the workspace's copies are the source of truth.

The compiled module is `taffeta._taffeta`; the package re-exports it.

## What the wheel carries

v0.1 was the sequential and waveguide engines, the coatings and the studies.
v0.2 adds the six items the plan's Phase F lists, each wrapped around the Rust
type that computes it:

| Item | Names |
|---|---|
| Point spread functions | `PupilFunction` (`compute`, `ideal`, `samples`, `amplitude`, `phase`, `bandwidth`, `cutoff_cpmm`), `GeometricPsf` (`compute`, `from_spot`, `samples`, `density_per_mm2`), `DiffractionPsf` (`compute`, `from_pupil`, `strehl`, `samples`, `total`) |
| Modulation transfer functions | `Mtf` (`geometric`, `geometric_from_spot`, `diffraction`, `diffraction_with`, `frequency_grid`, `tangential`, `sagittal`, `at`, `diffraction_limit`), `MtfCurve` (`frequencies_cpmm`, `values`, `at`, `frequency_at`, `area`), `diffraction_limited_mtf` |
| An exact reflectance | `LayerStack.reflectance_at` and `LayerStack.transmittance_at`, over arrays of `cos θ` and `λ` |
| A coated-face polarized trace | `Tracer.trace_polarized`, `Tracer.trace_polarized_source`, `Tracer.trace_polarized_unpolarized`, `PolarizedWaveguideBatch` (`power`, `s0`…`s3`, `diattenuation`, `retardance`, `ledger`) |
| Per-edge rim behaviour | `WallBehaviour` (`absorbing`, `polished`, `coated`), `EdgeWalls.edge`, `EdgeWalls.behaviour`, `EdgeWalls.coated` |
| Stokes on the eyebox | `Eyebox.accumulate_polarized`, `Eyebox.stokes_map`, `Eyebox.stokes_total`, `Eyebox.polarization_degree` |
| Path records | `PathRecord` and `PathStep` behind `TraceConfig.recording(count)`, read back as `WaveguideBatch.paths` |

Two representation choices are worth stating:

- **Path records are Python objects, not an array.** A path is a variable-length
  list per ray, so `Batch.paths` returns a `list[PathRecord]`, each tagged with
  its input `ray`, and each record's `surface_ids` / `kinds` / `energies` are the
  `(surface, interaction kind, energy)` triple along that branch. Recording is
  opt-in (`TraceConfig.recording(count)`, off by default) and follows the paths
  that *reach a detector*.
- **Everything else is a NumPy array.** PSF grids, pupil samples (complex128),
  MTF curves, Stokes maps, energies: no per-element objects.

The unreleased layer on top is Phase K's and the prism builder's, and it keeps
the same shape: a value object per setting, an array per curve.

| Item | Names |
|---|---|
| The cutoff policy | `CutoffPolicy` (`truncate`, `roulette`), `TraceConfig.with_cutoff_policy`, `TraceConfig.cutoff_policy` |
| A continuous source | `StochasticSource` and its `PupilDomain`, `FieldDomain`, `WavelengthDomain`, `Sequence` (`pseudo`, `sobol`), `Spectrum`, `StochasticSource.sample_batch`, `RayBatch.wavelengths_nm` and `.energy` |
| The sampled target loop | `TargetError` (`sampled`, `with_batch_rays`, `with_min_batches`, `with_max_rays`, `with_max_time`, `with_stop_metric`, `with_stop_rule`, `validate`), `StopMetric`, `StopRule`, `UniformityMetric`, `Tracer.trace_to_target_sampled` and `trace_to_target_sampled_polarized` |
| Uniformity with error bars | `SampledTrace`, `Uniformity` (`min`, `max`, `min_over_max`, `nine_point`, `cv`, `occupied`, `bins`), `UniformityEstimate` (`min_over_max_se`, `nine_point_se`, `cv_se`, `metric_value`, `absolute_se`, `relative_se`), `MIN_UNIFORMITY_BATCHES` |
| Many eye positions | `Eyebox.at_positions`, `Tracer.trace_sampled_positions` and `trace_sampled_positions_polarized`, `SampledPosition` |
| A sampled MTF | `Mtf.geometric_sampled`, `geometric_sampled_with`, `geometric_sampled_to_error`, `SampledMtf`, `MtfErrorTarget`, `MtfWavelengths`, `MtfFieldPatch`, `MtfSampleDomain`, `SampledMtfResult`, `PupilPattern.sobol` |
| The J3 draw options | `RouletteSampling` (`plain`, `eyebox_aware`, `guided`), `RouletteGuide` (`set_score`, `set_order_score`), `Tracer.with_guide` |
| The detector's tilt | `Detector(tilt_x_deg, tilt_y_deg, tilt_z_deg)`, `Detector.tilt_deg` |
| The classical prisms | `PrismSection` (`equilateral`, `right_angle`, `dove`, `vertices`, `faces`, `area_mm2`, `perimeter_mm`), `PrismBuilder` (`length_mm`, `face`, `ends`, `named`, `build`), `Prism` (`faces`, `face`, `ends`, `section`, `half_length_mm`, `add_detector`), and `PathStep.direction` |

### Tolerancing

`taffeta::tolerance` turns the ISO 10110 callouts of a Format 1 document into
random builds:

```python
import taffeta

model = taffeta.ToleranceModel.from_file(
    "crates/taffeta-py/examples/data/cooke_toleranced.assembly.json"
)
print(model)    # 27 tolerances, 39 dimensions, 1 finding, 1 build finding, and what they are

axis = taffeta.Metric.rms_wavefront(taffeta.Field.on_axis(), 587.5618)
evaluation = taffeta.Evaluation([axis], taffeta.BackFocus.best(axis))
report = taffeta.SensitivityReport.run(model, evaluation)
print(report.ranking(0)[0], report.rss(0))

run = taffeta.MonteCarlo(evaluation, [taffeta.Requirement.at_most(0.15)], trials=1024, seed=1)
result = run.run(model)
print(result.yielded, result.values.shape)
```

| Item | Names |
|---|---|
| The document | `ToleranceModel` (`from_file`, `from_text`, `tolerances`, `findings`, `build_findings`, `nominal`, `scaled`, `system`), `Tolerance`, `ToleranceFinding` |
| How it is sampled | `ToleranceOptions`, `Distribution`, `IrregularityModel`, `CenteringSampling`, `MeltCorrelation`, `PowerRule` |
| What is measured | `Evaluation` (`measure`, `compensate`), `Metric`, `MetricRays`, `BackFocus`, `NoCompensation`, `Measured` |
| One error at a time | `SensitivityReport` (`run`, `entries`, `ranking`, `order`, `rss`), `Sensitivity`, `RssPrediction` |
| Many builds | `MonteCarlo` (`run`, `trial`), `Requirement`, `MonteCarloResult` (`metrics`, `yielded`, `values`, `errors`, `failures`, `trial`), `MetricSummary`, `Yield`, `Interval`, `Trial` |
| The tolerances for a yield | `InverseTolerancing` (`solve`), `BudgetRule` (`fixed`, `leave_out`), `ToleranceBudget` (`outcome`, `reason`, `document`, `components`, `model`, `entries`, `findings`, `confirmation`, `rounds`), `BudgetEntry`, `BudgetRound`, `standard_values`, `StandardValues` |

- **Read the findings.** A callout without a rule is not sampled, so a yield can
  look better than the drawing allows. The `repr` counts the findings.
- **Choose the compensator.** `Evaluation` has no default for it. The paraxial
  focus does not see irregularity; `BackFocus.best` does.
- **Two error bars.** `Yield.share` has a Wilson interval, which treats trials as
  independent. `Yield.standard_error` comes from the spread between scrambles and
  knows about the Sobol points.
- **`ToleranceModel.system(errors)`** is the build before refocusing.
  `Evaluation.compensate` gives it as the run measured it.

`InverseTolerancing` goes the other way. It takes a run with its limits and a
required yield, and writes standard tolerance values into the document:

```python
document = taffeta.AssemblyDocument.from_file(
    "crates/taffeta-py/examples/data/cooke_toleranced.assembly.json"
)
search = taffeta.InverseTolerancing(
    run, 0.9, kinds={"tilt": taffeta.BudgetRule(cost=2.0), "index": taffeta.BudgetRule.fixed(0.0005)}
)
budget = search.solve(document)
print(budget.outcome, budget.reason)
budget.document.write("budget.assembly.json")
```

- **Read the outcome.** A target out of reach is a result, not an exception. The
  document then holds the best budget found, and `reason` says what is missing.
- **The lower end counts.** A budget passes when the lower end of the yield's
  interval reaches the required yield. More trials allow looser tolerances.
- **Mounts and air gaps are not simulated**, so the yield assumes they are exact.
- **Named components.** An assembly that names its parts returns them in
  `budget.components`. Save them too: the old files do not hold the budget.

### Detectors and sensors

A `CoherenceDetector` adds beams as fields, and a `ProjectingSensor` describes what
a flat sensor makes of the light:

```python
import taffeta

pitch_mm = 380e-6
plate = (
    taffeta.SlabBuilder(
        taffeta.Material.constant("glass", 1.8), taffeta.Material.constant("air", 1.0), 1.0
    )
    .size(12.0, 3.0)
    .region(taffeta.Face.bottom(), taffeta.GratingSpec(
        taffeta.Aperture.rectangular(0.5, 3.0).decentered(1.0, 0.0), pitch_mm, 0.0, [(1, 1.0)]))
    .region(taffeta.Face.top(), taffeta.GratingSpec(
        taffeta.Aperture.rectangular(5.0, 3.0).decentered(7.0, 0.0), pitch_mm, 0.0, [(-1, 0.3)]))
    .build()
)
eye = plate.add_detector(taffeta.Detector("eye", 5.0, 5.0, 3.0, center_x_mm=7.0))
corners = [(0.7, -0.3), (1.3, -0.3), (1.3, 0.3), (0.7, 0.3)]
launch = taffeta.BeamLaunch(
    [(x, y, -5.0) for x, y in corners], (0.0, 0.0, 1.0), 532.0
).with_field((1.0, 0.0, 0.0))
tracer = taffeta.BeamTracer(taffeta.BeamConfig(merge="none", polarized=True))
trace = tracer.trace_field_with_phase(plate, launch)

detector = taffeta.CoherenceDetector(
    eye, 50, 6, (4.5, 9.5), (-0.3, 0.3), taffeta.CoherenceMode.coherent()
).with_sensor(taffeta.ProjectingSensor().with_analyzer(taffeta.Analyzer.linear(0.0)))
detector.accumulate_complete_group(plate, [trace], 0, 0)
print(detector.signal_map().shape, detector.ledger.power.recorded)    # (6, 50), ...
```

| Item | Names |
|---|---|
| Beams with phase | `BeamTracer.trace_field_with_phase`, `BeamLaunch.with_field`, `PhasedBeamResult` (`fields`, `powers`, `directions`, `optical_paths_mm`, `path_difference_mm`, `polygon`, `holes`) |
| Fields on a detector | `CoherenceDetector` (`accumulate`, `accumulate_complete_group`, `with_sensor`, `energy_map`, `stokes_map`, `signal_map`, `channel`, `ledger`, `kept_beams`, `kept_bytes`), `CoherenceMode`, `CoherenceLedger`, `gaussian_coherence_length_mm`, `gaussian_coherence_weight` |
| The sensor | `ProjectingSensor` (`with_obliquity`, `with_response`, `with_analyzer`, `with_analyzer_mosaic`), `Obliquity`, `SensorResponse`, `Analyzer` |
| Rays on the sensor | `SensorMap` (`accumulate`, `signal_map`, `stokes_map`, `channel`, `ledger`), `SensorLedger` |
| Polarimetry | `recover_linear_stokes`, `recover_stokes` |

- **Axes.** Maps have the shape `(bins_y, bins_x)`, as the eyebox maps do. A Stokes
  map has a last axis of 4.
- **One group, one key.** Everything that interferes must be in one call.
  `accumulate_complete_group` marks its key as finished, and using that key again is
  an error.
- **Iterables are read first.** A generator of results is consumed before the
  deposit. All results of the group are in memory at that point.

### Prism coatings and polarized pupils

A roof prism splits its pupil in two, and the uncoated halves leave with different
polarizations. A `RoofCoating` corrects that, and a `JonesPupil` shows the image:

```python
import taffeta

prism = taffeta.amici_roof_with_coating(30.0, 20.0, taffeta.RoofCoating.ideal_phase_corrected())
screen = taffeta.Detector.at("exit", (-20.0, 13.0, 0.0), 40.0, 40.0, (0.0, -90.0, 0.0))
detector = prism.add_detector(screen)
face = dict(prism.roles)
orders = (("roof_a", "roof_b"), ("roof_b", "roof_a"))
spec = taffeta.PrismPupilSpec(
    launch_origin_mm=(13.0, -8.0, 0.0),
    launch_tilts_deg=(-90.0, 0.0, 0.0),
    size=64,
    diameter_mm=8.0,
    aperture=taffeta.Aperture.rectangular(8.0, 8.0),
    wavelength_nm=532.0,
    detector=detector,
    routes=[[face["entrance"], face[a], face[b], face["exit"]] for a, b in orders],
    output_axes=((0.0, 1.0, 0.0), (0.0, 0.0, 1.0)),
    bandwidth=(0.2, 0.2),
    ridge=taffeta.RidgeMask(prism.ridge, 0.02),
)
pupil = taffeta.trace_prism_pupil(prism, spec).for_polarization((1.0, 0.0))
print(taffeta.Mtf.diffraction_jones(pupil).tangential.values[16])
print(taffeta.DiffractionPsf.from_jones_pupil(pupil, 128).strehl)
```

| Item | Names |
|---|---|
| Metals | `MetalMirror` (`silver`, `aluminum`, `index`, `sample`), `WallBehaviour.coated_mirror` |
| Phase design | `optimize_phase_coating`, `PhaseLayer`, `PhaseCoatingDesign` (`stack`, `max_retardance_rad`, `min_reflectance`) |
| Coated roofs | `RoofCoating` (`bare`, `ideal_phase_corrected`, `stack`, `mirror`), `RoofPrismBuilder` (`pentaprism`, `roof`, `roof_coating`, `reflector_coating`, `build`), `amici_roof_with_coating` |
| The pupil | `trace_prism_pupil`, `PrismPupilSpec`, `RidgeMask`, `PrismPupil` (`transmits`, `jones`, `opd_mm`, `ridge_amplitude`, `for_polarization`), `Detector.at` |
| The image | `JonesPupil`, `DiffractionPsf.from_jones_pupil`, `Mtf.diffraction_jones` |

- **Axes.** Pupil arrays have the shape `(size, size)`, rows along the launch
  plane's y. A Jones matrix adds two axes of 2, and a `JonesPupil` one axis of 2.
- **A missed floor is not an error.** Compare `PhaseCoatingDesign.min_reflectance`
  with the floor. The metrics hold on the design grid only.
- **A `CoatingLut` belongs to its glass.** Between other media it falls back to the
  exact solve, which is slower and gives the exact result.

### Ghost analysis

`taffeta::seq::analysis::ghost` finds light reflected twice inside a lens:

```python
analysis = taffeta.GhostAnalysis.compute(system, 587.5618)
print(analysis.screen.paths[:5], analysis.screen.scores[:5])
for finding in analysis.findings:
    print(finding.path, finding.station.kind, finding.station.light.peak())
```

The screen is second order and on axis. `GhostOptions.field` moves the traced
rays only. Irradiance is per mm² for one unit of launched power. Names:
`GhostAnalysis`, `GhostScreen`, `GhostOptions`, `ScreenedGhost`, `GhostPath`,
`GhostFocus`, `TracedGhost`, `GhostStation`, `GhostLight`, `GhostFinding`,
`ghost_system`.

Systems with mirrors, tilted parts, gratings, thin lenses or gradient media have
their own analysis, which names a ghost by every surface it meets:

```python
analysis = taffeta.GhostRouteAnalysis.compute(system, 587.5618)
for ghost in analysis.traced:
    print(ghost.route.kind, ghost.route.reflections, ghost.route.wrong_orders, ghost.image)
```

A route whose grating order has no known efficiency has a `spot` and no power.
Names: `GhostRouteAnalysis`, `GhostRoute`, `GhostRouteStep`, `GhostRouteFocus`,
`GhostRouteSpot`, `GhostRouteStation`, `GhostRouteFinding`, `ScreenedGhostRoute`,
`TracedGhostRoute`, `ghost_route_system`.

### Hero footprints

A hero trace with ray differentials (`Tracer.with_differentials`) carries one
footprint per detector hit and companion wavelength:

```python
batch = tracer.trace_hero(prism, rays, taffeta.HeroConfig.for_colour())
footprints = batch.detector_footprints()   # du, dv: (hits, 4, 2); folded, valid: (hits, 4)
estimate = eyebox.irradiance_map_hero_differentials(
    taffeta.DifferentialEstimator(), prism, batch
)
```

As in the rest of the hero API, there are four companions.

### Assemblies

`AssemblyBuilder` joins solids that are already in place. It moves nothing: a joint
only checks that its two faces are where it says.

```python
cube = (
    taffeta.AssemblyBuilder()
    .prism("first", first)
    .prism("second", second)
    .joint(taffeta.Joint.coated(taffeta.FaceRef(0, 1), taffeta.FaceRef(1, 2), coating))
    .build()
)
screen = cube.add_detector(taffeta.Detector("screen", 45.0, 80.0, 80.0, tilt_y_deg=45.0))
batch = taffeta.Tracer(taffeta.TraceConfig.deterministic()).trace(cube, origins, directions, 587.6)
```

A joint decides what its face does, so it replaces what either part was built with
there. Only full matching faces can be joined, and overlaps away from the declared
joints are not detected. Add detectors to the `Assembly`, not to a part.

### Format 1 documents

`ComponentDocument` and `AssemblyDocument` hold a `taffeta.component/1` part or a
`taffeta.assembly/1` assembly. Both are immutable. To edit one, change its `dict` and
read it back:

```python
part = taffeta.ComponentDocument.from_file("lens.component.json")
data = part.to_dict()
data["surfaces"][0]["geometry"]["radius_mm"] = 63.0
edited = taffeta.ComponentDocument.from_dict(data)
for diagnostic in edited.validate():
    print(diagnostic.severity, diagnostic.code, diagnostic.path, diagnostic.message)
system = edited.build().system
edited.write("edited.component.json")

export = taffeta.export_system(system, "copy")
export.write("out", "copy.component.json" if export.component else "copy.assembly.json")
```

`from_dict` is as strict as the text parser: an unknown or misspelt key is a
`FormatError` that names it. Floats pass through `to_dict` and `from_dict` bit for bit.
An assembly finds its parts from the folder it was read from. Keep that folder when
you edit one: `AssemblyDocument.from_dict(data, folder=document.folder)`.
NumPy values are accepted; NaN and infinity are refused with their path.

`to_dict` follows the order of the schema, and sorts the keys of `meta` and `datums`.
An optional field that is not set is left out, and so is one that holds its default,
such as `stop: false` or an empty list. Some defaults, such as `conic` and
`conventions`, are always written. So `to_dict` of a file need not equal the file's
JSON, while the document it gives is equal.

`write` does not replace a file unless `overwrite=True`, and writes UTF-8 with LF line
ends. `export_system` writes a glass by name only if `catalogue` holds that material;
otherwise it writes `nd` and `Vd`, which give a model glass. A rebuilt export then
agrees with the original to better than 1e-8 (relative), not bit for bit. Coatings are
not exported, and `Format1Export.findings` says so.

`ToleranceModel.from_document` takes either document.

### Export

`export_file` writes a system for a viewer, a drawing or a CAD program. The file ending
names the format:

```python
options = taffeta.ExportOptions(name="Doublet", image_mm=92.0, fields=[0.0, 2.0])
taffeta.export_file(build, "doublet.glb", options)
notes = taffeta.export_file(build, "doublet.svg", options)
stl = taffeta.export_bytes(build, "stl", taffeta.ExportOptions(tolerance_mm=0.002))
```

| Ending | Content |
|---|---|
| `glb`, `gltf` | meshes, glass indices and rays, in metres |
| `svg`, `dxf` | a section with the rays in it, 1 unit = 1 mm |
| `step` | for a CAD program, in mm: lenses and plates as named solids, mirrors as surfaces |
| `stl` | the closed solids as triangles, in mm |
| `png`, `pdf` | the section; only in a wheel built with the feature of that name |

The files are for viewing and for mechanical work. The surfaces of the system stay the
source of truth: a mesh is within `tolerance_mm` of them. Arcs in SVG and DXF have the
radius of the prescription.

`export_file` returns a list of what the file leaves out, such as cement in an STL, or rays that leave the section plane. It does not replace a file
unless `overwrite=True`.

STEP writes planes, spheres and round edges exactly. An asphere is a swept profile, and a
freeform such as a Zernike surface a smooth spline; both are within 1e-6 mm of the surface
at every checked point. A face that cannot be written that way is left out and named in the
notes.

STL has no names, so a CAD program reads the two lenses of a doublet as one object.
`export_solids(build, "doublet.stl")` writes `doublet-l1.stl` and `doublet-l2.stl`
instead, and returns their paths.

PNG and PDF are off by default, because they make the wheel a third larger. To get them:

```sh
maturin build --release -m crates/taffeta-py/Cargo.toml --features png,pdf
```

Such a wheel holds about fifty more crates and a font. `licenses/Export-dependencies.txt`
has the BSD and Apache texts. Add the MIT notices of the other crates before you publish it.

A `SampledTrace` and a `SampledMtfResult` report an *estimate with its error*,
not a bound: the number is the mean over independent scrambles and the bar is
their jackknife or standard error, so it says the draw has settled, not that it
is right. `MIN_UNIFORMITY_BATCHES` (8) is the floor at which a jackknife
uniformity bar is calibrated, and the sampled loop enforces it whenever a
uniformity metric is what it stops on.

`LayerStack.reflectance_at` takes the film registry and the two medium indices
because a bare stack carries neither — the Rust `LayerStack::reflectance_at`
takes them too. `cos_theta` and `wavelength_nm` may each be a scalar or a 1-D
array: a scalar spreads over the other, two arrays must be the same length (or
one of them a single value), and anything else is a `CoatingError`.

Every trace, transform and fit runs with the GIL released (`Python::detach`), so
rayon's threads work while Python waits.

## Building

Nothing here needs a Python toolchain for a Rust user. The crate is a workspace
member but *not* a default member, so

```sh
cargo build          # the seven Rust crates, no Python
cargo test           # the same
```

never touch it. It is built with maturin, from a virtual environment outside the
repository:

```sh
python -m venv ~/pyenvs/taffeta-py
~/pyenvs/taffeta-py/bin/pip install maturin pytest numpy mypy
~/pyenvs/taffeta-py/bin/maturin build --release -m crates/taffeta-py/Cargo.toml
~/pyenvs/taffeta-py/bin/pip install --force-reinstall target/wheels/taffeta-0.2.1-*.whl
```

`maturin develop` works the same way from inside this directory.

An sdist carries the wheel's whole build:

```sh
~/pyenvs/taffeta-py/bin/maturin sdist -m crates/taffeta-py/Cargo.toml --out dist
~/pyenvs/taffeta-py/bin/pip install dist/taffeta-0.2.1.tar.gz
```

It has to, because `crates/taffeta-py` depends on the six engine crates by path;
maturin copies the workspace's `Cargo.toml`, `Cargo.lock` and every member's
sources into the tarball, and rewrites `[tool.maturin] manifest-path` so the
unpacked tree builds by itself. Building a wheel from the tarball alone, in a
scratch directory, is the check.

### Why `cargo test --workspace` needs no Python

`--workspace` reaches every member, this one included, and nothing on that path
needs an interpreter:

- `pyo3` carries `abi3-py310` and `extension-module`. The stable ABI means the
  crate can be built without finding an interpreter at all, and
  `extension-module` means `libpython` is not linked on any platform — there is
  nothing to link against a Python that is not installed.
- the lib target sets `test = false`, `doctest = false`, and the crate has no
  Rust bins or examples (the `examples/` here are Python), so `cargo test` has no
  test target to build for it. Asked with `--message-format=json`,
  `cargo test --workspace --no-run` emits no artefact for `taffeta-py` at all.
  The tests are Python, in `tests/`, and run under pytest against a built wheel.

`cargo build --workspace` and `cargo check --workspace` do compile it, to a
`cdylib` and to metadata respectively, and neither needs an interpreter either:
`PYO3_NO_PYTHON=1 PYO3_PYTHON=/nonexistent cargo build -p taffeta-py --release`
builds `_taffeta.dll` on a machine that has no Python at the path given. To
leave the crate out of a whole-workspace run, pass `--exclude taffeta-py`.

The one rule this crate does not inherit is `unsafe_code = "forbid"`: PyO3's
derive macros expand to `unsafe impl` blocks, so the lints are spelled out
rather than inherited.

## Tests

```sh
~/pyenvs/taffeta-py/bin/pytest crates/taffeta-py/tests
~/pyenvs/taffeta-py/bin/mypy --strict crates/taffeta-py/tests
```

They reproduce the numbers the Rust suite pins, through Python: the Cooke
triplet's EFL, the Optiland Cooke spot radii, all eighteen `.zmx` fixtures, a
waveguide energy ledger that closes, and the overhead of tracing 50 000 rays
from Python against the same trace in Rust.

v0.2 added three files' worth: `test_analysis.py` pins the Cooke triplet's Strehl
ratios, its FFT and geometric MTF and the wavefront RMS against
`crates/taffeta-seq/tests/psf_mtf_optiland.rs`, and the analytic gates (an ideal
pupil's diffraction-limited MTF, a traced parabola's unit Strehl, the pupils' own
Parseval identity) against `tests/psf_mtf.rs`; `test_coatings.py` grew the
`reflectance_at` / `transmittance_at` gates; `test_waveguide.py` grew the rim
behaviour, the TIR retardance, the coated-face polarized trace, the eyebox
Stokes maps and the path records. `test_overhead.py` gained the diffraction-MTF
measurement, against the same crate's ignored cost test. `test_examples.py` runs
the six examples.

Plan Phase H added `test_facets.py`, which reproduces the facet-array fixture of
`crates/taffeta-waveguide/tests/facet_array.rs`: the design's arithmetic, the
ledger's buckets, the out-coupled uniformity against the ungraded control, the
two draws' means held to four standard errors of the converged map, scalar and
Stokes, and the trace-to-target loop — a 5 % request reports met with an
estimated RMS under it, and the settings and accumulators it must refuse.

Plan Phase K added two more. `test_sampled_eyebox.py` reproduces
`crates/taffeta-waveguide/tests/sampled_source.rs`: the five-dimensional source
inside its disc, cone and band, a 512-ray run held to four standard errors of a
4 096-ray reference bin by bin, the ledger closing to `1e-10` in both trace
modes, a uniformity target that raises the batch floor to
`MIN_UNIFORMITY_BATCHES` and then meets 5 %, the multi-position helper against
three separate runs bit for bit, and the settings J4 folds in — the cutoff
policy, the guided draw, and the detector's tilt. `test_sampled_mtf.py`
reproduces `crates/taffeta-seq/tests/support/sampled_mtf.rs`: unit modulation
and zero error at zero frequency, the sampled curve against the binned one of
the same Sobol spot within `2π f δ + 3 SE`, a seed that fixes a band-and-patch
draw, and a target that extends to its cap or meets its ask.

The prism builder added `test_prism.py`, which reproduces
`crates/taffeta-waveguide/tests/prism.rs` through the binding, against closed
forms rather than against the builder: the equilateral prism's minimum deviation
`2·asin(n·sin(A/2)) − A` to 1e-9 with the internal ray at `A/2` from the base
normal and the exit at the face's midpoint, the right-angle prism's 90° turn past
the 41.81° critical angle with the hypotenuse's reflection the
total-internal-reflection branch, the Dove's parallel exit and inverted image at
two heights, the ends' edge bucket when absorbing and their transmission when
polished, a ledger that closes per ray, the sections' rejection rules as
`ValueError`, and a prism traced through a source grid and an eyebox exactly as a
plate is.

Tolerancing has `test_tolerance.py`. It runs
`crates/taffeta/examples/tolerancing_reference.rs` on the example's document and
expects every number to be equal: tolerances, findings, sensitivities, ranking,
RSS, percentiles, yields and each trial. It needs `cargo` and skips those tests
without it. `test_tolerance_budget.py` compares a budget with
`crates/taffeta/examples/inverse_tolerancing.rs` in the same way.

Detectors have `test_detectors.py`. It compares with
`crates/taffeta/examples/python_reference_detectors.rs` in the same way, and checks
the fringe contrast of crossing beams against its closed form.
`test_prism_coatings.py` does the same for the metals, the phase design, the
coated prisms and their PSF and MTF.

The tests read the repository's fixtures, so they are run from a
checkout even when the wheel under test was installed elsewhere.

## CI

`.github/workflows/python-wheels.yml` builds the artefacts on a `py-v*` tag or on
demand, and uploads them as workflow artefacts:

| Job | What it produces |
|---|---|
| `wheels` | `linux-x86_64` and `linux-aarch64` (manylinux2014), `macos-universal2`, `windows-x86_64` — abi3 wheels from `maturin-action` |
| `sdist` | `taffeta-0.2.0.tar.gz`, then a wheel built from that tarball in a fresh venv, with pytest and `mypy --strict` run against it |
| `test` | every wheel installed on Python 3.10 and 3.13 — the oldest and newest the wheel claims — with pytest, plus `mypy --strict` on one combination |

**Nothing is published.** The workflow holds no PyPI token, has no
trusted-publishing environment and no publish step; publishing will be a
separate, manual workflow, and the PyPI name `taffeta` still has to be claimed.

## Versioning and naming

The wheel has its own version cadence — plan Phase D — so `Cargo.toml` carries
the version explicitly (`0.2.0` here) and `pyproject.toml` takes it from there
(`dynamic = ["version"]`). It is named `taffeta` on PyPI. Nothing has been
published by this crate or by its workflow. `CHANGELOG.md` has what each release
carries.
