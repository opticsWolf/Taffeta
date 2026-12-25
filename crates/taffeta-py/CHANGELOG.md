# Changelog

The wheel's own cadence, as plan Phase D asks: `Cargo.toml` in this directory
carries the version and `pyproject.toml` takes it from there (`dynamic =
["version"]`), so a wheel release does not move the Rust crates.

**Nothing here has been published.** The name `taffeta` is unclaimed on PyPI, no
workflow holds a token, and every release below is a wheel built from this tree
and uploaded as a CI artefact. Publishing is a separate, manual step for the
owner to take.

## 0.2.1 — 2026-12-24

### Fixed

- **Rays on the edge of the stop are no longer lost to round-off.** Spots, MTFs and maps
  with rays on the edge, such as `PupilPattern.hexapolar`, may change where rays were lost.
- **The per-wavelength ledger of hero traces that split by dispersion is right.** Light of a
  split-off wavelength was booked under the first wavelength. Sums over the wavelengths and
  detector hits were right and are unchanged.
- **The Schmidt-Cassegrain of the catalogue** has its corrector in front of the secondary. It
  stood between the mirrors, where light would cross it on every leg. Focal length and
  mirrors are unchanged; the corrector's coefficient is solved again.
- **All analyses keep the rim of the beam** on a front surface that is concave to the
  object, such as the primary mirror of a telescope. The outer rays used to miss it.
- **Real aiming no longer replaces vignetted rays.** A ray blocked in front of the stop was
  replaced by one through another point of the stop, and spots and wavefronts counted it.
  Results of vignetted systems with `"real"` aiming change. If something in front of
  the stop blocks the chief ray, the wavefront now fails, as with paraxial aiming.
- **Real aiming no longer counts unreachable pupil points.** A pupil point that no ray can
  reach, because of a miss or total reflection, is now blocked as `"unreachable"` instead of
  being replaced by another point's ray. If no ray reaches the centre of the stop, analyses
  that need a chief ray fail with a clear message.
- **The tolerances of a cement between two parts are checked** when a Format 1 assembly is
  validated. Contradictions in them (`E030`, `E031`) went unreported.
- **The Zemax import no longer warns about ring-shaped apertures.** They are imported exactly;
  the message said otherwise.
- **The Stokes map of an `Eyebox` on a curved detector is right.** It used the normal at the
  vertex for every hit. Flat detectors are unchanged.
- **Curved surfaces in non-sequential scenes no longer split a ray twice.** A ray that hit a
  curved surface near a vertex at the scene's origin could hit it again at once. For rays aimed
  at the middle of a lens there, about a third of the light took such a path. Results of scenes
  with curved surfaces near the origin change. Waveguides and prisms with flat faces do not.
- **Pseudo-random source points change for a given seed.** `Sequence.pseudo()` points now have
  their own seed domain. Before, one seed for a source and a roulette trace gave ray *i* the same
  numbers for both. Sobol points and roulette draws are unchanged.
- **Hero roulette numbers change for a given seed.** Ray *i* of a hero batch now draws from the
  same per-ray stream as the scalar batch trace. Before, ray *i* of seed `s` had the stream of
  ray *i − 1* of seed `s + 0x9E37_79B9_7F4A_7C15`. Deterministic hero runs are unchanged.
- **The type stubs carry the coating-side API**: `CoatingSide`, `side` and `with_side` on
  `MirrorSpec`, `FacetSpec` and `FacetRow`, `coat_bottom` and `coat_top` on the three builders,
  and `WallBehaviour.mirror()`. They worked at runtime but failed `mypy --strict`.
- **`fold_mirror` and `System.with_image_plane`** accept a call without `semi_diameter_mm`, as
  their stubs said.

- **`AssemblyDocument.validate`** includes the errors of the parts, under
  `instances[i].component`.
- **A model glass is exported with its stated `nd` and `Vd`**, not with values computed from the
  fit, which differed in the last digits.

- **Polarized re-weighting tables** keep total reflection total on a face with an ideal coating.
  They applied the reflectance of the coating there and lost the rest.

### Tracing

- **`TraceConfig.with_relative_cutoff()`** measures `energy_cutoff` against the launch weight,
  so wide hero bundles are not cut harder than single wavelengths. `cutoff_reference` says
  which rule is set. The default stays absolute.
- **Glass can absorb along the path.** `System.with_bulk_absorption()` and
  `TraceConfig.with_bulk_absorption()` switch it on; it is off by default. Catalogue glasses use
  their measured internal transmittance, see `Material.bulk_extinction(wavelength_nm)`.
  `BeamConfig(bulk_absorption=True)` does it for `BeamTracer`, its re-weighting tables and the
  coherent detector; `PhasedBeamResult.slopes_per_mm()` tells how a footprint falls off. Control
  variates follow the `TraceConfig`.

### Laser gain

- **`GainMedium`** describes a pumped part by a factor per pass, a gain coefficient with a
  `Pump` shape, or `CrossSections`. **`SystemGain`** with `trace_with_gain` applies it in
  lens systems, and **`SceneGain`** with `Tracer.with_gain` in scenes.
- **`Pulse`**, **`GainStore`** and **`amplify`** let a strong pulse use up the gain.
- `GhostScreen`, `GhostAnalysis` and `GhostRouteAnalysis` take `gain=`.
  **`assembly_scenarios`** reads operating points from documents. Errors are `GainError`.
- `WaveguideBatch.gained`, `HeroTraceBatch.total_gained()` and `ScreenedGhost.gain`.

### Curved images

- **`Row.image()`** makes a row the image, which may be curved.
- **`SurfaceSpot`** measures a spot along a curved image. **`Mtf.geometric_on_surface`**,
  **`Mtf.geometric_sampled_on_surface`**, **`Mtf.diffraction_on_surface`** and
  **`PupilFunction.compute_on_surface`** count frequencies along it.
  **`ResolvedSystem.surface_cell_areas_mm2`** gives true cell areas. The defaults stay
  projected on the plane of the image's vertex.

### Tolerancing

- **Mounting errors are sampled.** Tilt, decenter, axial position and roll of parts and of
  groups of parts, cement wedge and bond thickness work in sensitivities, Monte Carlo,
  yield, refocus and, with a rule from the caller, in budgets. Documents that state such
  tolerances give a lower yield than before; `ToleranceOptions(mounting="reported")` gives
  the old results. `ToleranceOptions` also has `roll`.
- **`ToleranceModel.from_file(path)`** and **`from_text(text)`** read the ISO 10110
  tolerances of a `taffeta.component/1` or `taffeta.assembly/1` document. They are
  the first readers of Format 1 documents in Python. Every callout becomes a
  `Tolerance` or a `ToleranceFinding`. The `repr` of the model and of each Monte
  Carlo result counts the findings, and `str(model)` lists them.
- **`ToleranceOptions`** sets the distributions (`Distribution`), the shape of
  irregularity (`IrregularityModel`), `CenteringSampling`, `MeltCorrelation` and
  the `PowerRule`. Power is parabolic by default; `PowerRule.surface_normal()` is
  opt-in.
- **`Evaluation`** measures a list of `Metric` after `BackFocus.paraxial`,
  `BackFocus.best` or `NoCompensation`. `MetricRays` sets the rays.
- **`SensitivityReport.run(model, evaluation)`** applies one error at a time and
  gives the ranking and the RSS prediction.
- **`MonteCarlo`** draws all errors at once. `MonteCarloResult` has percentiles and
  yields with intervals, the standard error between scrambles, the failed builds,
  and per-trial NumPy arrays. `MonteCarlo.trial(model, index)` rebuilds one trial.
- **`examples/tolerance_yield.py`** runs all of it on a toleranced Cooke triplet.
- **`InverseTolerancing(run, required_yield).solve(document)`** finds the tolerances for a
  yield and writes them into the document. `BudgetRule` limits, fixes, weights or leaves out a
  tolerance. `ToleranceBudget` has the document, the share and sensitivity of each tolerance, the
  confirming run and the outcome in words. `standard_values()` lists the values it chooses from
  and their sources. `examples/tolerance_budget.py` shows it.

### Detectors

- **`Detector.with_curvature(radius_mm, conic_constant)`** makes a spherical or conic
  detector, such as a retina. `SensorMap` reads it in the local plane of each hit, takes
  `coordinates` (**`SensorCoordinates`**: projected, arc length or field angle), and has
  `cell_areas_mm2` and `irradiance_map`. **`sensor_cell_areas_mm2`** serves other maps.
  `CoherenceDetector` refuses a curved detector.
- **`SensorResponse.tabulated`** reads a sensor film from a table instead of solving it for
  every new angle, for light from both sides.
- **`BeamTracer.trace_field_with_phase(scene, launch)`** keeps the complex field and the
  optical path of every detector footprint in a `PhasedBeamResult`. **`BeamLaunch.with_field`**
  sets the launch's complex field, so two launches can have a known relative phase.
- **`CoherenceDetector`** adds the footprints of one coherence group as fields.
  `CoherenceMode` is incoherent (the default), coherent, or partially coherent with a
  spectral width. `accumulate` and `accumulate_complete_group` take any iterable of results.
  They read all of it before the deposit. A key used twice is a `WaveguideError`, and a
  failed call leaves the detector unchanged.
- **`ProjectingSensor`** projects the light on the sensor plane. It takes an `Obliquity`, a
  coated `SensorResponse`, and one `Analyzer` or a mosaic. **`SensorMap`** bins traced rays
  with it. `SensorLedger` and `CoherenceLedger` account for the power.
- **`recover_linear_stokes`** and **`recover_stokes`** turn four or six analyzer readings into
  Stokes parameters, over the last axis of an array.
- **`examples/coherent_detector.py`** shows fringes, their contrast on a flat sensor, and a
  polarimetric camera.

### Export

- **`export_file(source, path, options, overwrite=False)`** writes a `System`, a Format 1 build,
  a waveguide or a prism as GLB, glTF, SVG, DXF or STL. The file ending names the format. It
  returns what the file leaves out, and refuses to replace a file.
- **`export_bytes`** and **`export_text`** give the same content without a file.
  **`ExportOptions`** sets the mesh tolerance, the section plane, the rays and the labels.
- **STEP.** `export_file(system, "doublet.step")` writes exact or smooth faces for a CAD
  program: each lens and plate as a named solid, and each mirror as a surface. Aspheres and
  freeforms are included.
- **`export_solids(source, path, options, overwrite=False)`** writes each lens or plate to
  an STL file of its own, so that a CAD program keeps them apart.
- **Fixed in all 3-D formats:** a mirror that is also the stop was missing, and the edge
  between a round and a rectangular rim was twisted.
- **`export_formats()`** lists what the wheel writes. PNG and PDF are the cargo features `png`
  and `pdf`. They are off by default because both add 1.65 MB to a wheel of 5.2 MB. A wheel
  without them raises a `TaffetaError` that says so.
- **`examples/export_system.py`** writes a cemented doublet in every format.

### Prism coatings

- **`MetalMirror.silver()`** and **`.aluminum()`** are opaque reflectors for 400 to 700 nm.
  `WallBehaviour.coated_mirror`, `CoatingDesign.set` and `SensorResponse` accept them too.
- **`optimize_phase_coating`** searches film thicknesses for a small phase difference between s
  and p. It releases the GIL and returns a `PhaseCoatingDesign`.
- **`RoofCoating`** is bare, ideal, a stack or an opaque mirror. **`RoofPrismBuilder`** puts it on
  the roof of any roofed prism, and a coating on the flat reflector of a roof pentaprism.
  `amici_roof_with_coating` is the short form.
- **`trace_prism_pupil`** samples the polarized pupil behind a prism, with a `RidgeMask` for the
  ridge. `PrismPupil.for_polarization` gives a **`JonesPupil`**, which
  `DiffractionPsf.from_jones_pupil` and `Mtf.diffraction_jones` read.
- **`Detector.at(name, origin_mm, ...)`** puts a detector anywhere in the scene. The constructor
  can only place it on the z axis.
- **`examples/roof_coating_design.py`** designs a coating for a roof pentaprism and compares the
  images.

### Ghost analysis

- **`GhostRouteAnalysis`** finds ghosts in systems with mirrors, tilts, gratings, thin lenses
  and gradient media, and light in wrong grating orders. **`ghost_route_system`** unfolds
  one. `GhostOptions` has `unlisted_orders`, `wrong_order_reflections` and
  `extra_mirror_passes`.
- **`GhostAnalysis.compute(system, wavelength_nm, options)`** finds the second-order
  ghosts of a lens: a paraxial screen ranks them, the best and every one that
  focuses inside an element are traced with real rays, and `findings` lists places
  to check for damage. **`GhostScreen.compute`** runs the screen alone, and
  **`ghost_system(system, path)`** gives the unfolded system of one ghost.
  `GhostOptions` sets the run. The screen is on axis;
  `GhostOptions.field` moves the traced rays only. Refused systems raise `SeqError`
  with the engine's message.
- **`GhostOptions(polarization=(E_x, E_y))`** carries polarized light through every coating of
  a ghost's path. **`beam_radius_mm`** lights the lens beyond its entrance pupil, for ghosts that
  bring light through the stop which the direct path loses there. Without them the results are
  unchanged.
- **`GhostOptions(fourth_order_top_k=n)`** adds ghosts that reflect four times, for lenses with
  strongly reflecting surfaces. `GhostScreen.compute(..., fourth_order=True)` lists them all in
  `GhostScreen.fourth_order`. Their third and fourth reflections are in `again`, which
  `ghost_system(system, path, again)` takes as well.
- **`examples/ghost_analysis.py`** runs it on a Cooke triplet.

### Hero footprints

- **`HeroTraceBatch.detector_footprints()`** gives the ray-differential footprint
  of every detector hit and companion wavelength, as NumPy arrays of shape
  `(hits, 4, 2)`. Trace with `Tracer.with_differentials`.
- **`Eyebox.irradiance_map_hero_differentials(estimator, plate, batch)`**
  reconstructs a light-level map from them.
- **`examples/hero_footprints.py`** runs both on a dispersive prism.

### Assemblies

- **`AssemblyBuilder`** joins finished solids into one scene: `Prism`, `Pentaprism`,
  `Polyhedron` and `RoofPrism` parts, with `Joint.cemented`, `Joint.coated` and
  `Joint.air_gap` between `FaceRef`s. A contact joint becomes exactly one surface.
  `Tracer` and `Eyebox` take the `Assembly` as they take a `Prism`. A refused part
  or joint raises `ValueError` with the engine's message.
- **`PolyhedronBuilder`** and **`HalfSpace`** build a convex solid from face loops or
  from planes.
- **`examples/beamsplitter_cube.py`** builds the catalogue's 50:50 cube.

### Format 1 documents

- An assembly can carry **`groups`**, and mounting tolerances have **`roll_arcmin`** and
  **`pivot_mm`**. All are optional.
- **`ComponentDocument`** and **`AssemblyDocument`** read, check, edit, build and write
  `taffeta.component/1` and `taffeta.assembly/1` documents. `read_document` and
  `parse_document` choose the class from the `format` tag. Editing goes through
  `to_dict` and `from_dict`, which keep every float. A misspelt key is a `FormatError`,
  also inside a geometry, interaction, shape or datum.
- **`validate()`** returns `Diagnostic` records. **`build()`** returns a `ComponentBuild`
  or `AssemblyBuild` with the system, the `BuildFinding`s and, for an assembly, the
  faces and placements.
- **`export_system`** writes a sequential system as a `Format1Export`, and its `write`
  puts the component files where the assembly's paths point.
- **`ToleranceModel.from_document`** takes a document object.
- **`MaterialLibrary.presets()`** and `taffeta.presets()` now share their material
  objects, so an export can name a preset glass of a system built from another call.
- **`examples/format1_documents.py`** edits a doublet and writes it back.

### Glass catalogues

- **`MaterialLibrary.from_glass_dir(path)`** loads Taffeta's glass files, such as
  the vendor catalogues in `crates/taffeta-materials/data/glass`.
- **`MaterialLibrary.optical_materials()`** gives the built-in plastics, crystals,
  fused silicas, adhesives and liquids, and **`MaterialLibrary.extend(other)`** adds one library to
  another.
- **`AgfCatalog`** uses the reader of the glass converter. It now accepts
  zero-padded `CD` lines and formula 13, reads `TD` in the SI units the files use
  (before, `dn/dT` was far too small), and decodes non-UTF-8 files. An
  unreadable line no longer rejects the file: it is listed in the new
  `findings()`. `parse`, `from_file` and `parse_agf_text` take an optional `vendor`.
- **`presets()`** builds its Schott and Ohara glasses from those glass files. The
  indices are unchanged; the glasses now have the vendor's `dn/dT` and stated
  wavelength range.

### The coating side, and the in-coupler as a part of its own

#### Added

- **`Material.constant(name, index, extinction = 0.0)`** — the optional `k` makes a
  constant index absorbing, which is what a dye or a metal layer is and what makes
  a film's two sides reflect differently. Existing calls are unchanged.
- **`CoatingSide`** — `front()`, `back()`, `facing(direction)`, `flipped()`, and
  `side=` / `with_side(..)` / `.side` on `FacetSpec`, `FacetRow` and `MirrorSpec`:
  which side of a surface a stack was listed from. `coat_bottom(..)` and
  `coat_top(..)` on `SlabBuilder`, `FacetArrayBuilder` and `CascadeBuilder` take a
  stack listed **from the ambient side** on either face, applying the reversal the
  top face's frame needs.
- **`GuidedBeam`** — `GuidedBeam.momentum(n_sin_theta)` or
  `GuidedBeam.angle(radians)`: the guided beam an in-coupler is designed for, with
  `value` and `sine(plate_index)`.
- **`IncouplingPrism`** — the in-coupling prism as a part: `prism`, `guided`,
  `wavelength_nm`, `tilt_deg`, `edge`, `outward`, and `launch(plate_index)`
  answering `(input, guided)`. Build the array first, then
  **`FacetArray.attach(prism)`**, which puts the prism's one shared interface in
  place of that edge's wall and records `input_direction` / `guided_direction`.
- **`EdgeWalls.open_edge(edge)`** and **`EdgeWalls.edge_is_open(edge)`** — the rim
  with one edge left without a wall, which is where a part goes on. (A `Plate` and
  a `Cascade` still publish their walls as a flat list, so both refuse a rim with a
  hole in it.)
- **`WallBehaviour.coated(coating, side=None)`**, `.side` and `.with_side(..)` — a
  rim's stack now says which side of the wall it was listed from, the same way a
  facet's does. The default is the **plate's side**, which is a wall's own front
  and what a rim's coating has always meant here, so nothing moves unless a stack
  is written from outside: `side=CoatingSide.back()` installs it behind the
  reversal. `EdgeWalls.coated_from(side, coating)` does it for all four edges.

#### Fixed

- `repr(CoatingSide.facing(v))` prints `0.000` where a component is zero rather
  than `-0.000` after a `flipped()`.

#### Removed

- **`CouplingFace`** and **`FacetArrayBuilder.coupler(..)`**. The prism was a
  builder option that only a facet array had; it is now a value of its own that
  attaches to a built plate, which is what lets a second kind of coupler exist
  without every slab builder growing a branch. Migration:
  `FacetArrayBuilder(..).coupler(CouplingFace(prism, momentum, wavelength))` →
  `FacetArrayBuilder(..).build()` then
  `.attach(IncouplingPrism(prism, GuidedBeam.momentum(momentum), wavelength))`.
  Every example and test in this tree is updated; the surface ids do not move,
  because the prism takes the wall's place.

### Roof prisms and the pentaprism

#### Added

- **`PrismSection.pentaprism(face_mm)`** — the five-face section with the angles
  90°, 112.5° × 4, and **`Pentaprism`**: the entrance is perpendicular to the exit,
  the two reflectors are at 45°, and the truncation between them follows from
  closure. The two reflectors come mirrored, because 22.5° of incidence is below
  the critical angle. `Pentaprism.roles` / `surface("entrance" | "reflecting_a" |
  "truncation" | "reflecting_b" | "exit")` name the faces.
- **`amici_roof(leg_mm, length_mm)`** and **`roof_pentaprism(face_mm)`** — a
  general convex solid of plane facets (`Polyhedron`, watertight shared vertices,
  every face outward along its own `+z`) whose reflector is a roof: two halves
  meeting at a ridge, at 90° by default. `RoofPrism` exposes `faces`, `roles`,
  `surface(role)`, `ridge`, `ridge_angle_deg`, `vertices`, `face_vertices(i)` and
  `volume_mm3`, and is a scene a `BeamTracer` takes like a `Prism`.
- **`Pentaprism` and `RoofPrism` are scenes**: `trace`, `trace_polarized`,
  `Eyebox`, `BeamTracer` and the irradiance estimators take either one, the same
  way they take a `Plate`, a `Cascade`, a `FacetArray` or a `Prism`.

#### What the new geometry is pinned by

- A pentaprism's deviation is exactly `R(90°)` about the line where its two mirror
  planes meet, for every direction in the acceptance cone, in and out of the
  section, to `1e-12`; its direction map has determinant `+1`.
- A roofed prism's direction map has determinant `+1` where the same prism without
  the roof has `−1`, and the Amici's 90° deviation is a half turn about the ridge:
  exactly 90° for a beam in the section plane, `acos(2(k·ê)² − 1)` out of it.
- A ridge-angle error `ε` parts the two orders by exactly `n·√2·sin(2ε)` —
  `2√2·n·ε` for the small errors a real part has — in the oracle walk and in the
  trace to `6.5e-8` relative, with the two beams parting *across* the section. No
  textbook figure is compared against.
- The solids are watertight (every edge on exactly two faces), Euler closes
  (`V − E + F = 2`), the volume matches its closed form, and 10⁵ rays from random
  interior points each meet exactly one face.
- Polarization, against an independent 3-D Jones oracle: the field that leaves the
  last face is the oracle's vector component by component (`≤ 1.2e-15` for the
  Amici, `≤ 1.4e-15` for the roof pentaprism) over five states — s, p, +45°,
  circular left and right — and both roof orders, with the output Stokes vector in
  the exit face's own pair agreeing to `≤ 8.9e-16`. Each roof face is the Fresnel
  retarder at 60° (139° of retardance, unit modulus), the composite retards by
  `72.761227°` with no diattenuation, and an uncoated roof leaves a `+45°` input at
  `S₃/S₀ = 0.352472`: a roof that must keep its image needs P-coatings. Ridge-edge
  diffraction is out of scope.
- `Tracer.trace`'s stub now accepts a `Pentaprism` and a `RoofPrism`, which the
  binding always did; `mypy --strict` on the test suite is clean (18 files).

### M1c: trace once, re-weight without retracing (scalar and polarized)

#### Added

- **Exact beam tracer & M1c trace-once handles.** `BeamConfig`, `BeamLaunch`,
  `BeamResult`, `BeamTracer`, `ScalarDesign`, `CoatingDesign`,
  `SourcePolarization`, `ScalarReweightTable`, `ScalarReweightResult`,
  `PolarizedReweightTable`, `PolarizedReweightResult`,
  `SpectralPolarizedReweightTable`, and `SpectralReweightResult`.
- **Scalar monomial re-weighting** (`BeamTracer.trace_scalar_reweight`) merges
  unique `(surface, region, branch_kind)` exponent vectors with exact sparse
  cell overlaps for sub-millisecond design evaluations.
- **Polarized prefix-tree re-weighting** (`BeamTracer.trace_polarized_reweight`
  and `trace_polarized_reweight_spectral`) caches 2×2 complex Jones products per
  tree edge and evaluates pure Jones, partially polarized, or unpolarized inputs
  via the 2×2 coherency matrix, returning NumPy Stokes, power, degree of
  polarization, CIE XYZ, `Δu′v′`, and chroma-only `ΔE₀₀` maps with validity
  checks against geometry changes and TIR-to-transmission transitions.
- **`examples/reweight_optimize.py`** and **`tests/test_reweight.py`** running
  coordinate-search coating optimisation for a linearly polarized source and
  verifying scalar, polarized, spectral, and optimised results against
  independent full beam retraces.

### C: per-cell eyebox colour metrics, photometry, uncertainty and smooth colour maps

#### Added

- **Per-cell eyebox colour report (`ColourMap`).** `ColourWhite` (`map_mean`,
  `d65`, `source_xyz`, `explicit_xyz`, `explicit_uv_prime`,
  `from_wavelength_domain`), `PhotometricCalibration` (absolute `W · CMF` per
  cell, `lux`, and `cd/m²` via `taffeta-color::photometry`), `ColourEstimator`
  (`binned`, `adaptive_kde` with shared bandwidth across `[X, Y, Z]`),
  `ColourReportConfig`, `ConfidenceInterval`, `ColourSummary`,
  `ColourSummaryUncertainty`, and `ColourMap` (`xyz`, `xy`, `uv_prime`,
  `cct_k`, `cct_valid`, `delta_uv_prime`, `delta_e2000`, `luminance`,
  `excluded`, `display_rgb`, `xyz_se`, `u_prime_se`, `v_prime_se`,
  `delta_e2000_se`, `luminance_se`, `summary`, `summary_uncertainty`,
  `delta_e2000_against`, plus energy/XYZ closure fields).
- **Eyebox entry points.** `Eyebox.colour_map_from_hero` and
  `Eyebox.colour_map_from_hero_batches` (scalar and polarized hero batches,
  with leave-one-batch-out jackknife standard errors and Student-t 95 % CIs).
- **`examples/colour_eyebox.py`** and **`tests/test_colour_eyebox.py`**
  plotting an eyebox colour uniformity map on a graded TiO2 cascade and
  pinning D65 chromaticity, photometry, McCamy CCT validity, batched
  uncertainty, and shared-bandwidth KDE edge chroma.

### H: multi-line spectral source and hero-wavelength sampling

#### Added

- **Multi-line spectral source.** `SpectralLine` (`gaussian`, `lorentzian`,
  `split_gaussian`, `skew_normal`, `tabulated`) and `SpectralSource` (`single`,
  `d65`, `bounds`, `pdf`, `sample`, `mean_wavelength_nm`, `variance_nm2`,
  `normalized_weights`, `discrete_samples` with `"equal_power"`, `"wavelength"`,
  and `"wavenumber"` spacing), plus `WavelengthDomain.spectral`.
- **Closed-form visible PDF and chromaticity helpers.**
  `visible_wavelengths_pdf`, `visible_wavelengths_cdf`,
  `sample_visible_wavelengths` (Radziszewski et al. 2009 / pbrt-v4 / Mitsuba 3),
  and `cie_xy`.
- **Hero-wavelength waveguide tracing.** `HeroDensity` (`color`, `photometry`,
  `radiometry`, `response`, `visible_fallback`), `HeroImportance`, `HeroConfig`
  (`for_colour`, `for_flux`, `with_policy`, `with_dispersion_tol`),
  `HeroRayBatch`, `HeroTraceBatch` (`total_xyz`, `total_delivered`,
  `terminations`, `splits`, `hit_wavelengths_nm`, `hit_weights`, `hit_points`),
  `StochasticSource.sample_hero_batch`, `Tracer.trace_hero`,
  `Tracer.trace_hero_polarized`, and `Eyebox.xyz_map_from_hero`.
- **`tests/test_hero.py`** pinning D65 xy `(0.3127, 0.3290)` to `< 1e-4` with
  256 × 4 hero samples from Python, multi-line discrete weights/moments, and
  dispersive prism `Terminate` / `Split` + XYZ eyebox accumulation.

### L5: light-level maps (L1–L5) and M2 / M3 variance reduction

#### Added

- **Irradiance estimators and maps (`L1`–`L5`).** `MapGrid` (`around_points`,
  `extent`, `dx`, `dy`, `cell_area`), `SubBin` (`nearest`, `cloud_in_cell`),
  `EnergyReport`, `FoldReport`, `SheetReport`, `IrradianceMap` (`values`,
  `uncertainty`, `corrected_values`, `extent`, `energy`, `peak`,
  `peak_uncertainty`, `peak_is_lower_bound`, `energy_report`, `folds`, `sheets`,
  `warnings`), and `BatchIrradianceEstimate` (`mean`, `se`, `ci_half_width`,
  `batches`, `t_critical`, `energy_se`, `energy_ci_half_width`).
- **Four estimators.** `Binning`, `RayTubes` (`with_uncertainty`,
  `estimate_rectangular`), `DifferentialEstimator` with `FootprintKernel`
  (`gaussian`, `epanechnikov`), and `AdaptiveKde` (`knn`, `abramson`,
  `fixed_silverman`, `BandwidthRule`, `BoundaryHandling`, `estimate_points`)
  plus `ProgressiveKde` (Hachisuka et al. 2008 progressive radius shrink).
- **Waveguide eyebox and tracer hooks.** `Eyebox.grid`, `Eyebox.irradiance_map`,
  `irradiance_maps`, `irradiance_map_differentials`, `irradiance_map_batches`,
  `irradiance_map_polarized_differentials`, `irradiance_map_polarized_batches`,
  `Uniformity.from_irradiance`, `pupil_power_from_map`, `pupil_sweep_from_map`,
  and `Tracer.with_differentials` / `with_differential_cell_area`.
- **M3 weight windows and M2 control variates.** `WeightWindowConfig.from_guide`
  with `Tracer.with_weight_window`, plus `ControlMap`, `CvCoefficient`,
  `CvVarianceRatio`, `CvTrace`, and `Tracer.trace_to_target_sampled_cv`.
- **`examples/irradiance_maps.py`** and **`tests/test_irradiance.py`** checking
  the Gaussian KDE target, progressive shrink convergence, ray-tube curvature
  uncertainty, energy closure to `1e-12`, tubes-vs-differentials agreement, and
  M2/M3 variance reduction.

### Changed (2026-12-13)

- The licence is now **MPL-2.0** (was MIT OR Apache-2.0). The wheel ships
  `LICENSE`, `NOTICE.md` and the upstream MIT notices under `licenses/`.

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

- **Waveguide traces with six or more surfaces are faster**, about 1.1 to 1.4 times with all
  threads and up to 1.8 times with one, by a new search tree. Every result is unchanged.
- **Ray-tube maps cost less on one thread**: 10 % less, or 13 % with the uncertainty estimate.
  Irradiance is unchanged; uncertainties move in the last digits.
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

### Phase K (K5, with J4 folded in): sampled sources and a sampled MTF

Plan Phase K, item K5, carrying J4 by the owner's decision. The sampled estimators
of K1, K3 and K4 and the J3 draw options become Python names; nothing is
re-derived, so every number here is the engine's own.

#### Added

- **The cutoff policy** (K1). `CutoffPolicy.truncate()` and
  `CutoffPolicy.roulette()` on `TraceConfig.with_cutoff_policy`, with a
  `cutoff_policy` reader. `roulette` is the engine's default for a draw and
  removes the truncation's bias floor: a branch below the cutoff survives with
  probability `E / cutoff` and carries the cutoff, so a coarse cutoff keeps
  sampling what truncation would drop, and the per-ray ledger still closes. A
  deterministic trace truncates whatever the setting says.
- **The continuous source** (K3). `StochasticSource(origin, forward,
  wavelength_nm)` with `with_pupil` (`PupilDomain.disk`, `.rectangle`),
  `with_field` (`FieldDomain.cone`, `.rectangle`), `with_wavelength`
  (`WavelengthDomain.fixed`, `.band`, `.spectrum`), `with_pupil_axes`,
  `with_backoff`, `with_sequence`, `with_total_flux` and `sample_batch`, over
  `Sequence.pseudo()` and `Sequence.sobol()`. Each ray takes one five-dimensional
  point, so a power-of-two Sobol batch is stratified in all five dimensions at
  once. `Spectrum` is the tabulated density both a source and a sampled MTF can
  carry, sampled through the exact piecewise-linear inverse CDF. `RayBatch` grew
  `wavelengths_nm()` and `energy()` so a sampled batch says what it drew.
- **The sampled target loop and its error bars** (K3).
  `Tracer.trace_to_target_sampled` and `trace_to_target_sampled_polarized`
  against a `TargetError` (`sampled(rms)`, `with_batch_rays`, `with_min_batches`,
  `with_max_rays`, `with_max_time`, `with_stop_metric`, `with_stop_rule`,
  `validate`), returning a `SampledTrace`: `map`, `error` and `relative` as
  `(bins_y, bins_x)` arrays, plus `rms`, `bins`, `uniformity`,
  `per_batch_uniformity`, `rays`, `pilot_rays`, `batches`, `outcome`, `met` and
  `seconds`. `Uniformity` is the pooled map's `min`/`max`, `min_over_max`,
  `nine_point` and `cv` over its `occupied` of `bins`; `UniformityEstimate` adds
  the leave-one-batch-out jackknife standard errors and
  `metric_value`/`absolute_se`/`relative_se`; `MIN_UNIFORMITY_BATCHES` (8) is the
  batch floor a uniformity error bar is calibrated at, enforced both by
  `TargetError.with_stop_metric` and by the loop. `StopMetric.map_rms`,
  `.uniformity_relative(metric)` and `.uniformity_absolute(metric)` select what
  the loop measures, with `UniformityMetric.min_over_max`, `.nine_point` and
  `.cv` for the uniformity forms.
- **Many eye positions** (K3). `Eyebox.at_positions(detector, positions_mm, ...)`
  and `Tracer.trace_sampled_positions` /
  `trace_sampled_positions_polarized`: one shared ray set per batch, binned into
  every window, one `SampledPosition` (`map`, `error`, `relative`, `rms`, `bins`,
  `uniformity`, `efficiency`, `batches`) per position. It agrees bit for bit with
  tracing each position on its own under the same seed.
- **The sampled geometric MTF** (K4). `Mtf.geometric_sampled`,
  `geometric_sampled_with` and `geometric_sampled_to_error`, over
  `SampledMtf(points, scrambles, sequence)`, an `MtfErrorTarget` in modulation
  units, and the optional dimensions of `MtfSampleDomain` (`MtfWavelengths.mono`,
  `.band`, `.spectrum`, `MtfFieldPatch`, `seed`). The result,
  `SampledMtfResult`, carries `mtf`, `frequencies_cpmm`, `tangential` and
  `sagittal`, one `tangential_standard_error` and `sagittal_standard_error` per
  value, `points`, `scrambles`, `image_hits` and `target_met`.
  `PupilPattern.sobol(points, seed)` is the same sampling for a spot diagram, so
  the two analyses can share a pupil draw.
- **J3's draw options** (J4). `RouletteSampling.plain`, `.eyebox_aware` and
  `.guided` on `TraceConfig.with_roulette_sampling`, with a `roulette_sampling`
  reader; `RouletteGuide(surfaces)` with `set_score` and `set_order_score`, which
  `Tracer.with_guide` freezes onto a tracer; and `StopRule.estimate` /
  `.conservative` through `TargetError.with_stop_rule`. A guided target-error run
  without a supplied table trains one in a pilot pass and reports it in
  `pilot_rays`, on `TargetedTrace` as well as `SampledTrace`.
- **The detector's tilt** (J4). `Detector` takes `tilt_x_deg`, `tilt_y_deg` and
  `tilt_z_deg` about its own centre in the engine's `Frame.from_tilts_deg`
  convention, with a `tilt_deg` reader. A plain translation is still the old
  surface bit for bit.
- **`examples/sampled_eyebox.py`** and **`examples/sampled_mtf.py`**: a
  three-position eyebox study with jackknife error bars on every uniformity
  metric, plus a uniformity-target loop; and the Cooke triplet's sampled MTF on
  and off axis with a bar per frequency, its agreement with the binned curve
  priced in binning shift plus three standard errors, a ±0.004 target run, and a
  polychromatic, field-averaged curve.

#### Tests

94 pytest against the installed wheel, `mypy --strict` clean on `tests/` and on
the package's stubs, `cargo clippy` and `cargo doc` clean. `tests/test_sampled_eyebox.py`
(10 tests) and `tests/test_sampled_mtf.py` (5) reproduce the Rust suite's gates:

- the five-dimensional source samples inside its disc, cone and band, the batch
  sums to the source's flux, a rectangle with a tabulated spectrum and a 1 mm
  back-off lands on the coupling plane, and the same seed is the same batch;
- a 512-ray sampled run's map is within four estimated standard errors of a
  4 096-ray reference bin by bin, and every ray's ledger closes to `1e-10` in both
  trace modes;
- a 5 % relative CV target raises the floor to 8 batches and is met;
- the multi-position helper equals three separate runs exactly, scalar and
  polarized, with the efficiency as the map's own total over the source's flux;
- at a 0.2 cutoff the roulette policy delivers 0.65 where truncation delivers
  0.25, and both ledgers close — which is K1's whole point;
- a detector turned 90° about its normal catches nothing, one leaned 45° about
  `y` catches the guided light inside the slab, and both ledgers close;
- the sampled MTF is 1.0000 with zero error at zero frequency, agrees with
  `Mtf.geometric` of the same Sobol spot within `2π f δ + 3 SE` at all eight
  value pairs, reproduces the same draw from the same seed, and reports `met` or
  `target_met: false` at the cap.

### The prism builder: classical prisms from Python

`taffeta-waveguide`'s `PrismBuilder` — a 2-D section extruded into a closed solid
of plane facets — now crosses the boundary. The faces are `Refractive`, so total
internal reflection is the true one and a prism is a scene the tracer already
walks; nothing is re-derived, so the angles below are the engine's.

#### Added

- **The sections.** `PrismSection(vertices)`, and the three classical ones by
  name: `equilateral(side_mm)`, `right_angle(leg_mm)`, `dove(bottom_mm,
  height_mm)`. `vertices`, `faces`, `area_mm2` and `perimeter_mm` read the 2-D
  geometry back; the rules are the engine's, so a clockwise, self-crossing or
  degenerate outline is a `ValueError` carrying its message.
- **The builder.** `PrismBuilder(prism_material, ambient, section)` with
  `length_mm`, `face(index, WallBehaviour)`, `ends(WallBehaviour)`, `named` and
  `build`, the plate builders' shape. It takes the same `Material` and
  `WallBehaviour` wrappers, and the faces default to polished (refraction with
  its Fresnel ghost) with the ends absorbing, booked at an edge.
- **The solid.** `Prism`: `faces`, `face(i)`, `ends`, `section`,
  `half_length_mm`, `add_detector` and `__len__`. Its scene is a plate's — a
  `Prism` is a scene owner like `Plate`, `Cascade` and `FacetArray`, so `Tracer`
  and `Eyebox` take it by the same argument and `trace_source` launches into it.
- **`PathStep.direction`**: a recorded step now carries the unit direction the
  branch left in beside its point, which is what makes an exit angle a
  measurement from the trace rather than from where a detector stood.
- **`examples/prism_deviation.py`**: the three prisms against their closed forms
  — minimum deviation, the 90° turn at the 45° hypotenuse, the Dove's parallel
  and inverted exit — plus the ends' ledger, with a plot when matplotlib is
  present.

#### Tests

`tests/test_prism.py`, 10 tests, reproducing
`crates/taffeta-waveguide/tests/prism.rs` through the binding: the equilateral
prism's minimum deviation `2·asin(n·sin(A/2)) − A` to 1e-9 with the internal ray
at `A/2` from the base normal and the exit at the face's midpoint, the
right-angle prism's 90° turn past the 41.81° critical angle with the reflection
the hypotenuse's own, the Dove's parallel exit and inverted image at two heights,
the ends' edge bucket when absorbing and their transmission when polished, a
ledger that closes per ray to 1e-12, the presets' rejection rules, and a prism
traced through a source grid and an eyebox like a plate. 105 pytest against the
installed wheel; `mypy --strict` clean on `tests/` and on the stubs.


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
