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
