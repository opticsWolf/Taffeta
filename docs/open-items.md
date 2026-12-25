# Open items

As of 2026-12-25. Collected from the reports of all work since 0.2.0, which are all kept
in this directory. The reports have the details; this list says what is still open.

## Planned next

- Absorption inside glass for the beam tracer, then re-weighting, then control variates
  ([report](bulk-absorption-report.md), section 6).
- Merge `dev` and `dev_catalogue` when the generator work there is committed.

## Waiting for a quiet machine

| Timing | Commands in |
|---|---|
| Hero bundles, and a profile of them | [hero report](hero-cutoff-and-width-report.md) |
| Sensor with the film table, and curved maps | [curved sensor report](curved-sensor-report.md), section 10 |
| Ghost routes through mirrors and gratings | [ghost report](ghost-analysis-report.md) |
| Tolerancing with mounting errors | [mounting report](mounting-tolerances-report.md) |
| Traces without gain against `ff8eed8f` | [laser gain report](laser-gain-report.md), section 9 |
| Packets with absorption against packets without | [absorption report](bulk-absorption-report.md), section 3 |
| `tests/test_overhead.py` of the Python binding | the test itself |

## Waiting for the owner or for data

- The texts of ISO 10110 and ISO 12123, for the drawing sheet (F10), the wording of the
  form-power rule, the ISO steps and the ISO 10110-11 defaults.
- Costs and limits of a workshop, and standard values for mounts with a source.
- The stop size of the Kurata 1998 lens: 25 mm on a radius of 21.0069 mm.
- The go-ahead for PyPI, and for updating `main`.
- Profile-guided builds on Linux through CI.

## Known defects and limits

**Tracing**

- `fresnel::power` ignores the extinction of the first medium: 2.5e-11 at `k = 3e-6`.
- Paraxial aiming ignores a decentered stop, about 9 %. Real aiming is right.
- The launch fix for rays at the rim of a concave front surface is only on
  `dev_catalogue` (`40ef41b6`). The ghost analyses on `dev` work around it.
- Crossing parts are found at their vertices only.

**Tolerancing**

- The RSS prediction is too narrow for the decenter of an element on axis.
- A tilted stop differs from Optiland by 2.8e-9 mm, unexplained.
- More than 32 tolerances use pseudo-random numbers beyond the Sobol dimensions.

**Stochastic runs**

- The check for light that grows without limit tests three rays only.
- Roulette with high gain needs a weight window.
- `Terminate` has a high variance near the critical angle.

**Measurements and tests**

- The uncertainty estimate of tube maps costs 38 % of the trace; the target is 10 %.
- The one-surface row of milestone section 17.7 has no bench.
- Two Python timing tests are fragile. Python tests on Linux, on macOS and with
  Python 3.10 cover less than on Windows.

## Left out until a design needs it

| Area | Left out |
|---|---|
| Laser gain | saturation in scenes, spontaneous emission, thermal lenses, rate equations, a document's scenario in a scene |
| Coherence | sums on curved sensors, axicon, Powell and Fresnel detectors, merged and stochastic traces, tabulated spectra |
| Sensors | demosaicing, response inversion, microlenses, crosstalk, quantum efficiency, noise |
| Ghosts | beam splitters and pancake lenses, sixth order, light through a mirror, light that skips surfaces, `route_system` through gradients, a screen off axis, damage thresholds; no published doublet number was reproduced |
| Mounting errors | image sensor and object, seating datum, other test areas, slope and wavefront callouts, lot variation, radius and power on toroids and freeforms |
| Prisms | concave solids (P4), partial joints, collision checks, automatic placement, cement of finite thickness, tunnelling through air gaps, diffraction at the ridge, sequential wedge presets, erectors on `AssemblyBuilder` |
| Coatings | protected metal mirrors, film data from production, a roof coating combined with a metal reflector |
| Light-level maps | differentials for other deflecting surfaces, scattering surfaces, KDE at sharp edges, UV and IR in the colour densities |
| Beam tracer | merged beams for reflective arrays, cloud-in-cell Stokes |
| Format 1 and export | the deferred ISO fields, STEP colours and glass names, PNG and PDF in the default wheel |
| Speed and new methods | GPU, path guiding, differentiable tracing, Gaussian beamlets, and the hero ideas ranked in the [hero report](hero-cutoff-and-width-report.md) |
| Viewer | step V6 |
| Other | small ideas from the Opossum review |
