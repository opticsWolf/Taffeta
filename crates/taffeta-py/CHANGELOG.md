# Changelog

The wheel's own cadence, as plan Phase D asks: `Cargo.toml` in this directory
carries the version and `pyproject.toml` takes it from there (`dynamic =
["version"]`), so a wheel release does not move the Rust crates.

**Nothing here has been published.** The name `taffeta` is unclaimed on PyPI, no
workflow holds a token, and every release below is a wheel built from this tree
and uploaded as a CI artefact. Publishing is a separate, manual step for the
owner to take.

## Unreleased

Plan Phase G, item G3: release readiness, still without publishing anything.

### Added

- `examples/`, three runnable scripts: `cooke_analysis.py` (Seidel, Zernike,
  spot, PSF and MTF), `waveguide_eyebox.py` (expansion plate, eyebox map, Stokes
  maps) and `coating_reflectance.py` (`LayerStack` reflectance against angle and
  wavelength). Each prints its numbers; matplotlib is optional, and plotting is
  skipped when it is absent. `tests/test_examples.py` runs all three.
- `docs/render_api_reference.py`: the API reference, generated from
  `_taffeta.pyi` into one Markdown page. The page is generated, so it is not
  committed; the script, and the command in the README, are.
- This changelog.

### Changed

- CI: the Linux wheels are built on manylinux2014 (was `manylinux_2_28`), an
  sdist is added, and every wheel is tested on Python 3.10 and 3.13. The sdist
  job builds a wheel from the tarball alone and runs the suite against it. Still
  artefacts only: no token, no publish step, no trusted-publishing environment.
- The README documents installing from a wheel, the supported platforms, the
  examples and the API reference command, and says plainly that nothing is on
  PyPI yet.

### Phase H (H3): the facet array, and roulette on it

Plan Phase H, item H3: the Python side of H2's `FacetArrayBuilder`, the
reflective waveguide family real designs are made of. Still no publication.

#### Added

- **The facet-array waveguide.** `FacetArrayBuilder` (`new`, `size`, `named`,
  `facet`, `row`, `coupler`, `coat_faces`, `walls`, `build`), `FacetSpec`,
  `FacetRow`, `CouplingFace` and the built `FacetArray`, whose `facets`,
  `coupler`, `walls`, `input_direction`, `guided_direction`,
  `guided_angle_rad` and `thickness_mm` read back as they do in Rust. A
  `FacetArray` is a scene owner like `Plate` and `Cascade`, so `Tracer` and
  `Eyebox` take it by the same argument; `add_detector` puts the eye on it.
- **The design helpers.** `out_coupling_facet(guided_sin)` — the tilt that
  out-couples a guided beam to the plate normal, with `normal`, `through`,
  `tilt_rad` and `tilt_deg` — plus `turning_normal(incoming, outgoing)` for a
  2-D array's turn facets and `equal_output_reflectances(n)` for the ideal
  splitter ladder.
- **The roulette settings.** `TraceConfig.eyebox_aware(seed, detector)` is the
  three-scheme set beside `deterministic()` and `roulette(seed)`;
  `draw(seed)` turns the same limits into a draw without restating the cutoff,
  and `with_seed` and `with_max_interactions` complete the knobs. `eyebox`,
  `max_interactions` and `look_ahead` (`"two_surface"` when a draw knows where
  the eye is, `"none"` otherwise) are read-only, so what a draw will do can be
  read before it runs. The ray count is the batch's length: several batches over
  the same rays with different seeds are independent draws.
- **The eye for explicitly launched rays.** `Eyebox.accumulate_rays` and
  `Eyebox.accumulate_polarized_rays` bin a batch from `Tracer.trace` /
  `Tracer.trace_polarized` as field 0 and wavelength 0; `accumulate` stays the
  door for a `SourceGrid` batch, whose field and wavelength indices it keeps.
  The map and the four Stokes maps come back as NumPy arrays as before.
- **Tracing to a target error** (H2b). `Tracer.trace_to_target` and
  `Tracer.trace_to_target_polarized` trace batches of roulette rays until the
  *estimated* relative RMS error — the standard error of the mean over the bins
  holding 1 % of the map, taken from the spread between batches and from nothing
  else — is at or below `target_rms`, and stop on `min_batches`, `max_rays` or
  `max_time` otherwise. `batch_rays` is the batch's size (the bundle, cycled when
  it is shorter), `energy` is the flux each ray carries as in `Tracer.trace`, and
  the eyebox passed in must be an empty definition with one field and one
  wavelength, because the loop bins into fresh copies of it: an accumulator that
  already holds a map is refused rather than silently offset. The result is a
  `TargetedTrace`: `map`, `error` and `relative` as `(bins_y, bins_x)` arrays,
  and `rms`, `reported_bins`, `rays`, `batches`, `outcome` (`"met"`,
  `"ray_cap"`, `"time_cap"`), `met` and `seconds`.
- **`examples/facet_waveguide.py`**: the 40-facet, 1.5 mm design of report §17
  — graded SiO2 films from 20 to 50 nm, a prism of n = 1.70 on the −x end face,
  a 5 × 5 launch, an 8-bin eye 8 mm up — traced deterministically and drawn
  eyebox-aware, with the ledger, the uniformity, a 5 % trace to a target error,
  the Stokes sums and a plot when matplotlib is present.
- **`tests/test_facets.py`**, 11 tests: the design's arithmetic (θ/2 tilt, the
  63.43° and 10.30° bands, the two films' reflectances against the report), the
  ledger's buckets as the report prints them, the uniformity of the graded array
  against the ungraded control, the three schemes' configuration, the scalar and
  the Stokes roulette means held to four standard errors of the converged map,
  the target-error loop (a 5 % request reports met with an estimate under it, the
  two caps, and the settings and accumulators it refuses), the 2-D layout (two
  rows at right angles, a `turning_normal` turn facet, its map spread along y),
  the `ValueError` a bad parameter raises, and a single `FacetSpec` placed by
  hand. `tests/test_examples.py` runs the new example too.

#### Tests

75 pytest against the installed wheel, `mypy --strict` clean on `tests/` and on
the package's stubs. The facet tests reproduce the Rust fixture's numbers:
`delivered 0.496964 | edge 0.291155 | escaped 0.178462 | cutoff 3.342e-2`,
836.2 interactions per ray at `1e-4`, and `min/max` 0.358 with nine-point 0.464
on 8 of 8 bins; the 2-D array delivers 0.2128 of its input at 23 031
interactions per ray at `1e-6`, as the report states.

## 0.2.0 — 2026-12-11

Plan Phase F, item F4: the six surfaces a 0.1.0 wheel could not reach, each
wrapped around the Rust type that computes it. Ten new names, 93 in total.

### Added

- **Point spread functions.** `PupilFunction` (`compute`, `ideal`, `samples`,
  `amplitude`, `phase`, `bandwidth`, `cutoff_cpmm`), `GeometricPsf` (`compute`,
  `from_spot`, `density_per_mm2`, `peak`) and `DiffractionPsf` (`compute`,
  `from_pupil`, `strehl`, `samples`, `total`), over the `taffeta-seq` PSF code
  the Optiland comparison pins.
- **Modulation transfer functions.** `Mtf` (`geometric`, `geometric_from_spot`,
  `diffraction`, `diffraction_with`, `tangential`, `sagittal`, `at`,
  `diffraction_limit`), `MtfCurve` (`frequencies_cpmm`, `values`, `at`,
  `frequency_at`, `area`) and the scalar `diffraction_limited_mtf`.
- **An exact reflectance.** `LayerStack.reflectance_at` and
  `LayerStack.transmittance_at`: the coating solve over arrays of `cos θ` and
  `λ`, scalar or 1-D, without the lookup table's tolerance. `R + T = 1` to
  `1e-12` on a lossless stack.
- **A coated-face polarized trace.** `Tracer.trace_polarized`,
  `trace_polarized_source` and `trace_polarized_unpolarized`, returning a
  `PolarizedWaveguideBatch` with `power`, `s0`…`s3`, `diattenuation`,
  `retardance` and a `ledger` whose buckets close.
- **Per-edge rim behaviour.** `WallBehaviour` (`absorbing`, `polished`,
  `coated`), `EdgeWalls.edge`, `EdgeWalls.behaviour` and `EdgeWalls.coated`, so
  each of the four rims of a plate can answer differently.
- **Stokes on the eyebox.** `Eyebox.accumulate_polarized`,
  `Eyebox.stokes_map`, `Eyebox.stokes_total` and `Eyebox.polarization_degree`:
  four arrays per field and wavelength, with `S₀` the energy map cell for cell.
- **Path records.** `TraceConfig.recording(count)` turns on per-branch recording;
  `WaveguideBatch.paths` returns `PathRecord`s of `PathStep`s — the `(surface,
  interaction kind, energy)` list of the branches that reach a detector.

### Changed

- `LayerStack.reflectance_at` takes the film registry and the two media
  indices, because a bare stack carries neither — the Rust signature does the
  same.
- Every new trace, transform and fit call releases the GIL (`Python::detach`),
  as the 0.1.0 calls already did.

### Tests

61 pytest against the installed wheel, `mypy --strict` clean, and the
Python-to-Rust overhead at 0.87–0.95× on the waveguide benchmarks.

## 0.1.0 — 2026-12-11

Plan Phase D: the first wheel. PyO3 0.30 with `abi3-py310`, so one file covers
every CPython from 3.10; maturin builds it; `numpy` carries every array that
used to be a per-element Python object. 83 exported names. Nothing published.

### Added

- The package `taffeta`, with the compiled module `taffeta._taffeta`, the type
  stubs `_taffeta.pyi`, `py.typed`, and the dual MIT/Apache-2.0 licence and
  `NOTICE.md` in the wheel's `dist-info/licenses/`.
- **Materials.** `Material` (`constant`, `vacuum`, `model_glass`, `n`, `nk`),
  `MaterialLibrary` (presets plus `insert_index` and `insert_model_glass`),
  `AgfCatalog`, `presets()` and `parse_agf_text()`.
- **Import.** `load_zmx`, `load_zmx_text`, `ImportedSystem` and
  `ImportReport` with `ImportWarning`s: every `.zmx` fixture the Rust importer
  reads, read here.
- **Sequential.** `Row` (`sphere`, `even_asphere`, `mirror`, `grating`, `dummy`,
  solves, tilts, decenters), `SystemBuilder`, `System`, `ResolvedSystem`,
  `Paraxial`, `Field`, `PupilPattern`, `Launcher`, `SpotDiagram`, `Wavefront`,
  `SeidelSums`, `ZernikeFit`, `TraceBatch`, `PolarizedBatch`, and the module
  functions `trace`, `trace_polarized` and `launch`.
- **Waveguide.** `SlabBuilder`, `CascadeBuilder`, `Plate`, `Cascade`, `Face`,
  `Edge`, `Aperture`, `GratingSpec`, `EdgeWalls`, `Detector`, `MirrorSpec`,
  `TraceConfig` (`deterministic`, `roulette`, energy cutoff, max depth),
  `SourceGrid`, `FieldGrid`, `PupilGrid`, `Rays`, `RayBatch`, `Tracer`,
  `WaveguideBatch` and `Eyebox`, whose map comes back as a NumPy array.
- **Coatings.** `Layer`, `LayerStack` (`quarter_wave_ar`, `bragg_mirror`,
  `partial_mirror`), `MaterialRegistry`, `Coating`, `CoatingSample`,
  `CoatingLutBuilder`, `CoatingLut` with `response(cos θ, λ)` vectorised over
  NumPy inputs, and the `quarter_wave` helper.
- **Studies.** `Singlet`, `Achromat`, `diffractive_slab`, `reflective_slab`,
  `cooke_triplet_50mm`, `double_gauss_100mm`, `plano_convex`, `fold_mirror`,
  `projector_source` and the `FieldGroup`/`ProjectorPlacement`/
  `ProjectorSource` trio.
- **Errors.** `TaffetaError` as the base of one subclass per Rust error enum:
  `CoreError`, `SeqError`, `WaveguideError`, `CoatingError`, `FormatError`,
  `MaterialsError`. The message is the Rust one, unchanged.
- The GIL is released around every trace, transform and fit, so rayon's threads
  run while Python waits.

### Tests

38 pytest in a clean venv against the wheel, reproducing the numbers the Rust
suite pins: the Cooke triplet's EFL, the Optiland spot radii, all eighteen
`.zmx` fixtures and a waveguide ledger that closes. `mypy --strict` clean, and
0.98–1.02× the same trace in Rust at 50 000 rays.
