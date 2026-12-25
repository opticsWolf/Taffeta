# Open items

As of 2026-12-25. Collected from the reports of all work since 0.2.0, which are all kept
in this directory. The reports have the details; this list says what is still open.
Performance targets that are not met are in [results, section 6](results.md#6-open-targets).

## Waiting for a quiet machine

| Timing | Commands in |
|---|---|
| Hero bundles, and a profile of them | [hero report](hero-cutoff-and-width-report.md) |
| Sensor with the film table, and curved maps | [curved sensor report](curved-sensor-report.md), section 10 |
| Ghost routes through mirrors and gratings | [ghost report](ghost-analysis-report.md) |
| Tolerancing with mounting errors | [mounting report](mounting-tolerances-report.md) |
| Traces without gain against `ff8eed8f` | [laser gain report](laser-gain-report.md), section 9 |
| Packets and beams with absorption against those without | [absorption report](bulk-absorption-report.md), section 3 |
| `tests/test_overhead.py` of the Python binding | the test itself |
| Coherent detector: a projecting sensor, and partly coherent light at steep crossings | no bench yet, see the [report](coherent-detector-report.md) |

## Waiting for the owner or for data

- The texts of ISO 10110 and ISO 12123, for the drawing sheet (F10), the wording of the
  form-power rule, the ISO steps and the ISO 10110-11 defaults.
- Costs and limits of a workshop, and standard values for mounts with a source.
- The stop size of the Kurata 1998 lens: 25 mm on a radius of 21.0069 mm.
- Lens files that the [export report](a8-export-report.md) counted before the latest
  additions: twelve have a negative edge thickness, thirteen declare no stop.
- The go-ahead for PyPI, and for updating `main`.
- Profile-guided builds on Linux through CI. Linux arm64 and macOS wheels need a machine
  of their own kind to train on.

## Known defects and limits

**Tracing**

- `fresnel::power` ignores the extinction of the first medium: 2.5e-11 at `k = 3e-6`.
- Paraxial aiming ignores a decentered stop, about 9 %. Real aiming is right.
- Crossing parts are found at their vertices only.
- The energy cutoff is absolute by default, so wide hero bundles lose more light to it.
  `with_relative_cutoff` avoids that.
- With absorption: outside the measured wavelengths a glass keeps its last value, which is
  far too small in the deep ultraviolet. A re-weighting table keeps the absorption it was
  traced with. Weight windows ignore absorption, which costs only noise. See the
  [report](bulk-absorption-report.md), section 5.
- An absorbing rim in the slab fast path takes its light without the loss of the last run.
  That part is booked under `edge`; the light in the detector is right.
- `CoatingLut` on a high-index medium keeps an error near 1e-2 just before grazing incidence,
  however fine the table. The cause was not studied.
- `System.with_image_plane` puts vacuum behind the lens, which changes the focal length of an
  immersed design.

**Laser gain** ([report](laser-gain-report.md), sections 3 and 6)

- Two passes that meet in a pumped part at the same moment are treated one after the other.
- The energy cutoff can drop a weak ghost in front of a strong amplifier.
  `with_cutoff_headroom` lowers it.
- The ghost screen does not see apertures. In one case the traced gain was three times the
  screen's. The traced powers are right.

**Ghosts** ([report](ghost-analysis-report.md))

- Something in the way of the light, such as a secondary mirror, casts a shadow only if the
  prescription has an aperture for it.
- A grating order without an efficiency is listed without a power. `TableEfficiency` returns
  0 for an order missing from its table.

**Re-weighting**

- `culled_power_bound` of the re-weighting method is far too large when `max_depth` cuts
  off the main beam.

**Tolerancing**

- The RSS prediction is too narrow for the decenter of an element on axis.
- A tilted stop differs from Optiland by 2.8e-9 mm, unexplained.
- More than 32 tolerances use pseudo-random numbers beyond the Sobol dimensions.
- A datum surface with a centering error of its own counts as nominal, with a finding.
- Less transmitted light is reported, but does not fail a build.
- Surfaces with form errors have no quick test for rays that miss them.
- The parabolic power rule is off by more than 4 % on spheres steeper than about
  D/R = 0.8. `PowerRule` offers the other rule; aspheres measured along the normal are open.
- Texture, imperfections, laser damage, coating requirements, blanks and diameter are read
  and reported, but have no effect on a build.

**Stochastic runs**

- The check for light that grows without limit tests three rays only.
- Roulette with high gain needs a weight window.
- `Terminate` has a high variance near the critical angle.

**Maps and detectors**

- `BandwidthRule::Knn` follows the number of hits, not their energy. Use `Abramson` for
  hits of very unequal weight.
- Confidence intervals of colour maxima and percentiles need at least 8 batches.
- Lumens are exact for the CIE 1931 2° observer only.
- The coherent deposit runs on one thread.
- Ray differentials blur a sharp edge by about one cell. Tubes and beams keep it sharp.
- On a curved detector no choice of local axes is free of twist far from the vertex: 13 % of a
  turn at a slope of 30°. The scalar maps of the eyebox are per projected area there;
  `sensor_cell_areas_mm2` gives the true areas.

**Export and Python**

- Between rims of different shape the solid's edge is a choice; mesh and STEP differ there by
  up to 7 % in volume. Only one CAD kernel has read the STEP files.
- STEP splines are checked to 1e-6 mm at sample points, not in between. A sharp axicon with
  its tip beside the centre of the aperture is left out.
- STL holds closed solids only, so mirrors and prisms built from single faces are missing.
  Use STEP or glTF for them.
- A section through a tilted curved surface leaves that surface out, with a note.
- A Format 1 export carries no coatings, and a component export does not say where the image
  is. The findings say so.
- A long Python call cannot be stopped with Ctrl-C.

**Builds and CI**

- Two material tests, against the Optiland database and for water, pass on CI without
  testing, because their data is not in the repository.
- `cargo update` in `viewer/` breaks its Linux build until gpui drops an old dependency. CI
  does not check the viewer on Rust 1.88, which it declares. A dependency of it,
  `proc-macro-error2`, will be refused by a future Rust.
- 16 plastics have no thermal coefficients, because the published ones are implausible.

**Measurements and tests**

- The uncertainty estimate of tube maps costs 38 % of the trace; the target is 10 %.
- The one-surface row of milestone section 17.7 has no bench.
- Two Python timing tests are fragile. Python tests on Linux, on macOS and with
  Python 3.10 cover less than on Windows.

## Left out until a design needs it

| Area | Left out |
|---|---|
| Laser gain | saturation in scenes, in single rays and in ghosts, spontaneous emission, pumping during the pulse, thermal lenses, rate equations, a document's scenario in a scene; gain in beams, re-weighting, control variates, spots, wavefronts and packets; pumped gradient-index parts, light that turns round inside a saturating part |
| Coherence | sums on curved sensors, axicon, Powell and Fresnel detectors, merged and stochastic traces, tabulated spectra |
| Sensors | demosaicing, response inversion, microlenses, crosstalk, quantum efficiency, noise, a surface past its equator, light scattered from one side of a bowl to the other |
| Eye model | gradient-index lens, Stiles-Crawford weighting, dispersion of the media, cone density by field, decentred pupil and fovea |
| Ghosts | beam splitters and pancake lenses, reflection at a grating besides its orders, sixth order, light through a mirror, light that skips surfaces, `route_system` through gradients, a screen off axis, damage thresholds; no published doublet number was reproduced |
| Mounting errors | image sensor and object, seating datum, other test areas, slope and wavefront callouts, lot variation, radius and power on toroids and freeforms |
| Prisms | concave solids (P4), partial joints, collision checks, automatic placement, cement of finite thickness, tunnelling through air gaps, diffraction at the ridge in the tracer (the pupil bridge has it), a changing magnification in the pupil bridge, sequential wedge presets, erectors on `AssemblyBuilder` |
| Coatings | protected metal mirrors, film data from production, a roof coating combined with a metal reflector, other bands for the metal presets, a grating in-coupler as a `Coupler` |
| Light-level maps | differentials for other deflecting surfaces, scattering surfaces, KDE at sharp edges, UV and IR in the colour densities |
| Beam tracer | merged beams for reflective arrays, cloud-in-cell Stokes |
| Format 1 and export | the deferred ISO fields, STEP colours and glass names, PNG and PDF in the default wheel |
| Speed and new methods | the Sobol trace on the branch `experiment/j2-rqmc` (no clear gain), GPU, vectorised elementary functions, tabulated freeform sags, path guiding, differentiable tracing, Gaussian beamlets, one geometry trace for all wavelengths where glass dispersion plays no part, and the hero ideas ranked in the [hero report](hero-cutoff-and-width-report.md) |
| Python | `ProjectingSensor.expose`, compensators written in Python, `ToleranceModel.perturbations`, `IrradianceAnalysis`, complex coating amplitudes; the reasons are in the reports on [detectors](f6-python-detectors-coatings-report.md) and [tolerancing](t5-python-tolerancing-report.md) |
| Viewer | step V6: direct drawing without a copy, editing with a live trace, spot and eyebox maps in a side panel |
| Other | small ideas from the Opossum review |
