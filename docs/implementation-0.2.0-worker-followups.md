# Taffeta 0.2.0 worker follow-ups

This register covers the work reported against the [0.2.0 implementation
plan](implementation-plan-0.2.0.md), including P3 and all four Wave 3
worktrees, as integrated through `dev` at `d65db761`. Points closed since then are
marked with their date, last on 2026-12-25. What is open today, from every wave, is in
the [list of open items](open-items.md). Each section records
what still needs work, the limits of the evidence, and any deviation from the
plan. The [December plan](plan-2026-12.md) retains the full designs.
[Results §8](results.md#8-raw-data) indexes historical worker
reports for the earlier development phases.

## A1 · D2 beam phase and detector coherence

- **Detector coverage.** Coherent and partially coherent deposits currently
  require polarized, unmerged M1 footprints. Merged traces lack a per-beam
  field and the phase trace refuses them. Stochastic tracers remain outside
  the implementation. Since 2026-12-24 `CoherenceDetector::with_sensor` applies
  D1's projection, response and obliquity to each beam before the sum.
- **Spatial integration.** Diagonal power uses exact polygon–cell overlap.
  Interference used one OPL evaluation at the centroid of each overlap, exact
  for parallel beams only. Closed 2026-12-24: the phase integral over the
  overlap is exact for crossing beams too.
- **Spectrum.** Partial coherence uses a symmetric Gaussian in wavenumber and
  a narrowband wavelength-to-wavenumber FWHM conversion. Tabulated and
  asymmetric spectra, caller-supplied coherence functions and their complex
  spectral phase are outside the current model.
- **Isolation and reference.** Wavelength isolation is automatic. Source
  point and polarization state are caller-provided tags. Calls in one group
  must share a phase reference even when launched separately. Independently
  phased orthogonal states need distinct tags to avoid coherent Stokes terms.
  The incoherent bit-identity fixture used one detector. The coherence
  accumulator filters by detector ID, while the general cell map can include
  more than one detector.
- **Scale.** Closed 2026-12-24: deposits are incremental, and
  `accumulate_complete_group` keeps no beams. A quiet run gave 70 times
  the old speed at 128 source points.
- **Status correction.** The phase-only report predates detector overlap
  integration, common-frame Jones/Stokes readout, spectral coherence weighting
  and the laser/LED pupil-expander check. The coherence report supplies those
  results. The [coherent detector report](coherent-detector-report.md) closes
  its crossing-beam and sensor limitations.

[D2 phase tracking](d2-beam-phase-report.md) ·
[D2 detector coherence](d2-coherence-report.md)

## A2 · D1 projecting sensor

- **Inputs.** The opt-in Rust sensor consumes polarized point hits on a plain,
  planar absorbing detector with one fixed normal. Polygon beams and coherent
  sums are covered by `CoherenceDetector::with_sensor`. Curved sensors followed on
  2026-12-25 for point hits ([report](curved-sensor-report.md)); coherent sums on them
  are still refused. The sensor
  evaluates its own optional interface response. The caller supplies
  wavelength for that response because a hit does not carry wavelength.
- **Polarimetry.** Mosaic recovery assumes one Stokes vector and uniform
  illumination across the tile. Demosaicing and response inversion are
  unimplemented. At oblique incidence the recovered Stokes vector describes
  the field projected onto the sensor plane.
- **Sensor physics and verification.** The model uses a normalized complex
  refracted p axis for absorbing sensor media. Since 2026-12-24 a test checks it
  against independent complex Fresnel equations to 1e-12.
  Microlenses, crosstalk, quantum efficiency and noise are outside the model.
  The [Python bindings](f6-python-detectors-coatings-report.md) landed on
  2026-12-24, and the [throughput](f7-measurements-report.md) was measured.
- **Integration.** Closed 2026-12-24: the projected field enters
  `CoherenceDetector`, and fringe contrast against crossing angle matches the
  closed form. The D1 normal-incidence,
  oblique closed-form and mosaic acceptance checks passed for the point-hit
  implementation.

[D1 projecting sensor](d1-sensor-report.md)

## A3–A5 · P1–P3 roof and compound prisms

### P1 · Jones pupil and ridge

- The bridge covers caller-selected primary paths onto a planar exit detector.
  It indexes the Jones pupil on the collimated launch grid and assumes no
  spatially varying magnification. Ridge width is in the projected pupil
  plane. The mask uses exact unobscured cell area as a cell-averaged amplitude.
- Amici Stokes, opposite phase between pupil halves, ridge diffraction and
  MTF checks passed for the stated fixture. The bridge takes about 7.2 µs a
  sample, and the mask nothing measurable ([F7](f7-measurements-report.md)). C1's separate roof ray-trace timings do not time the pupil
  pipeline.

[P1 Jones pupil](p1-jones-pupil-report.md)

### P2 · Coating recovery and metal reflectors

- The pre-integration Navette/LUT gate passed with two independent one-film
  Airy fixtures, covering frustrated TIR and an evanescent exit at sampled
  off-grid queries. It needed a regression test with zero solver changes.
- The Amici recovery fixture uses a lossless, constant-index MgF₂/TiO₂ model.
  The pentaprism optimizer uses a caller-selected material sequence, bounded
  thicknesses, and a sampled wavelength and incidence grid. Its reported
  recovery and reflectance bounds apply to those samples and the interleaved
  verification points. The stack uses bulk dispersion fits for its thin films.
  Fabrication, deposition-dependent index and fabricated-stack verification
  are outside the evidence.
- The silver and aluminum presets represent unprotected opaque half-spaces
  over 400–700 nm. Fallible queries reject out-of-band wavelengths.
  Infallible queries clamp finite wavelengths to the band. Validation
  isolated the 22.5° separate pentaprism reflector with ideal roof correction
  at 524, 532 and 540 nm. It does not establish performance for a protected
  stack, another angle or band, or the combined dispersive roof and metal
  reflector.

[P2 frustrated TIR gate](p2-tir-gate-report.md) ·
[P2 Amici recovery](p2-amici-coating-report.md) ·
[P2 dispersive pentaprism](p2-pentaprism-design-report.md) ·
[P2 metal reflectors](p2-metal-reflector-report.md)

### P3 · Independent oracles and shared-face assemblies

- **Oracle scope.** The Schmidt–Pechan and air-spaced Abbe–König passed the
  independent primary-ray, polarization ledger, interface-power and Jones
  pupil comparisons for the named prescriptions at 587.5618 nm. Abbe–König
  uses two ideal mirrors in its first part. Its reported axial glass path was
  corrected from 127.9264068712 to 144.8969696197 mm using the raised ridge.
  The tests cover the disclosed axial and tilted rays, one pupil grid per
  fixture, and a geometric air-gap control. They do not establish coherent
  tunneling across that gap.
- **Builder scope.** `AssemblyBuilder` takes caller-positioned convex prisms
  and polyhedra, with declared, full matching faces. Placement, partial-face
  or concave joints, global collision and undeclared-contact detection, and a
  finite-thickness cement layer as a joint are outside the builder. The
  [Python bindings](f6-python-ghosts-assemblies-report.md) landed on 2026-12-24. A thin film can represent cement optically. The oracle's separate
  finite equal-index-layer control does not add a builder feature.
- **Migration.** The cemented Amici and the 50:50 and polarizing cubes use the
  builder. The builder worker reported byte-identical before/after scene dumps
  and 120 traced rays each. The two air-spaced erectors still use their earlier
  merge path; their oracle passes are evidence for their prescriptions. The
  worker also reproduced the three `taffeta` baseline failures listed below on
  its clean `12fe08a6` checkout. P4 general concave solids remains on demand.

[P3 oracle](p3-oracle-report.md) ·
[P3 shared-face builder worker summary](plan-2026-12.md#p3-compound-prisms-convex-parts-cemented-or-air-spaced)
(the shared-face worker supplied a completion message and plan notes) ·
[builder contract](../crates/taffeta-waveguide/src/assembly.rs) ·
[assembly tests](../crates/taffeta-waveguide/tests/assembly.rs)

## A6 · T1–T4 tolerancing

- **T1 residuals.** A nonzero `SagDelta` uses the base-conic seed and Newton
  intersection without a conservative miss-cull slab. It adds a Zernike
  departure. Radius and power still require rebuilding a supported radial
  base, with no freeform curvature-change helper. The perturbation API also
  lacks an object-medium entry; callers can replace the system's public
  object medium. T2–T4 supplied the Format 1 model and sampler, measured form
  cost, and fixed the T1 first-surface centering defect that moved the launch
  frame. The original T1 report records the earlier, narrower state.
- **Unsupported or report-only callouts.** Closed 2026-12-25: part mounting, instance
  placement, cement wedge and bond thickness are sampled
  ([report](mounting-tolerances-report.md)). The rest of this item stands. Wavefront requirements at component
  or assembly scope, slope, coating requirements, material lot variation,
  and ISO 10110-11 defaults have no sampled mapping. Surface and
  bulk imperfections, texture, LIDT, raw blanks, finished cemented-assembly
  material callouts, diameter and general mechanical or standards metadata
  remain report-only or have no perturbation. See the field-level inventory
  in the T1 report and the T2–T4 mapping and findings for current behavior.
- **Placement, form and datum limits.** One centred circular test area is
  supported for form. Other test-area geometries, positions and subaperture
  sweeps leave form unsampled. A datum with its own centering callout is held
  nominal with a finding. Format 1 has no seating-face datum. Thickness edits
  that move a surface sideways are also unsampled. Shapes without a single
  curvature, including biconic, toroidal, roof, axicon and Fresnel, have no
  radius or power mapping.
- **Form power convention.** The implementation retains the plan's parabolic
  height rule, Δc = 8·ΔPV/D². Exact axial sag, used in Optiland, differs by up
  to 11% on the steep Cooke surface. The two conventions agree on the
  comparison when the same Δc is applied. Decided 2026-12-24: 0.2.x keeps the
  parabolic rule. A rule along the surface normal is studied as T8.
- **Compensation and vignetting.** Paraxial refocus is insensitive to
  irregularity. Best-focus search can evaluate it through the chosen metric.
  Metrics use surviving rays, and lower transmission is reported without
  automatically failing a build. Common comparison pupil points should stay
  off the stop rim.
  The reported Cooke RSS spread agreed with Monte Carlo within 0.4% at
  10% tolerance scale. That comparison covers the stated fixture and metric.
- **Statistical coverage.** Wilson yield and pooled order-statistic intervals
  have nominal independent-trial coverage. Scrambled Sobol trials within one
  scramble are dependent. Yield also reports the standard error across
  independent scrambles. The 77.8% Cooke yield used best axial wavefront focus
  and illustrative limits, with nominal interval 76.5–79.0%. It read 78.0%
  before the seed fix of 2026-12-24.
- **Sobol acceptance and bounds.** The 15-dimensional follow-up met the 2×
  trial-count target for the Cooke 90th-percentile estimate. The 27- and
  39-dimensional variance ratios are 1.4–5.1 (1.8–3.6 before the seed fix of
  2026-12-24) with about 25% relative
  uncertainty. At 39 dimensions the 32 strongest dimensions use Sobol and
  the remainder use pseudo-random draws. The measured improvement is
  workload-dependent.
- **External reproduction and cost.** The Optiland scripts ran outside the
  repository. The tests retain reference numbers and the example prints
  inputs. The stop-tilt discrepancy of 2.8e-9 mm has no confirmed line-level
  explanation. The one-thread Cooke wavefront trial rose from 133 µs to
  755 µs with six irregular surfaces. The 32-thread run measured about
  10,600 trials/s with paraxial focus and 710 trials/s with best-focus search.
- **Deferred work.** The T5 [Python bindings](t5-python-tolerancing-report.md)
  and [T6 inverse budgeting](t6-inverse-tolerancing-report.md) landed on
  2026-12-24. T7b drawing sheets remain open. T7a schema work is already in place for P1/P2. Its P3
  schema work is on demand. The drawing sheet depends on A8's SVG-to-PDF
  path. Python runtime tests were outside the T2–T4 worker run.

[T1 perturbation](t1-perturbation-report.md) ·
[T2–T4 tolerancing](t2-t4-tolerancing-report.md)

## A7 · Second-order ghost analysis

Closed 2026-12-25 ([report](ghost-analysis-report.md)): the Optiland comparison, polarized
light, light outside the entrance pupil, fourth order as an option, and systems with
mirrors, gratings, tilts, thin lenses and gradient media through `RouteAnalysis`. Still
open: a published doublet number, sixth order, surfaces that both transmit and reflect,
a screen off axis and damage thresholds. The points below record the first version.

- **Reference gap.** The doublet agrees with independent hand-derived
  conjugates and the non-sequential engine. No published numerical result
  was reproduced. The published sample cited in the report lacks the
  prescription. An Optiland ghost comparison was untried.
- **Model coverage.** The screen ranks second-order, rotationally symmetric
  refracting paths with mean s/p reflectance. Fourth order and above,
  and polarized reflectance remain open. The
  [Python bindings](f6-python-ghosts-assemblies-report.md) landed on 2026-12-24.
  Mirrors, gratings,
  thin lenses, gradient media, negative gaps, carried or surface-local
  coordinate breaks and astigmatic lenses are refused. Coating-query errors
  propagate.
- **Field, aperture and intensity.** The paraxial screen is on-axis.
  `GhostOptions::field` affects the traced rays only. Default launch fills the
  nominal entrance pupil and can miss ghosts formed by rays that the direct
  path's stop would block. `pupil_radius_mm` can widen it. The ray-tube peak is
  grid dependent and capped by a diffraction estimate. The damage finding is
  a concentration flag; material damage thresholds are outside the model.
- **Second-pass deviation and performance.** The real-ray pass includes
  internal foci as well as the top K by image score by default, since an
  internal focus can rank poorly at the image. The 22.3 µs median for 45
  ghosts includes resolve and launch setup for bare surfaces. Coated-screen
  timing, including its 55 queries for ten surfaces, is 251 µs, or 11.1 µs with
  the film cache ([F7](f7-measurements-report.md)).

[A7 ghost analysis](ghost-analysis-report.md)

## B1–B3 · Wheel and runtime speed

### B1 · Opt-in PGO

- Manual native Linux and Windows x86-64 CI wiring is in place and defaults
  off. The workflow uploads wheel artifacts. PyPI publishing remains gated
  under C3.
- The worker measured 1.103× median on one 50,000-ray slab workload using
  Windows, one thread and a shared machine. The slab arrays were bit-identical
  and the installed PGO wheel passed 137 Python tests. The full ignored
  benchmark suite, default-thread speedup and a Linux counterpart are outside
  that evidence. The report's profile-training test count predates the
  current baseline failures.
- Cross-built Linux aarch64 and macOS universal2 cannot train by running
  their instrumented binaries on the build host. They use the default path
  until native training is available. Retrain after edits within the same
  dirty checkout because the profile stamp records the commit and a dirty
  marker.

[B1 PGO wheel](pgo-wheel-report.md) ·
[CI workflow](../.github/workflows/python-wheels.yml)

### B2 · Runtime SIMD

- The baseline build dispatches four-lane packets at runtime using pulp's
  V3 feature check, with a portable SIMD fallback. The forced-scalar Rust
  test and installed baseline Windows wheel met the 4.5× goal on the tested
  host. The 5.24× wheel result compares two Python APIs with different return
  work. The Rust benchmark compares matched kernel output.
- The ≤1.35× polarized/scalar packet target was met for field-only tracing.
  The Fresnel operator path measured 1.42×. The navette entrance fixture
  measured 1.18× field-only and 1.51× with the operator. Keep those cases
  distinct from the fair field-only gate. The report's benchmark coverage is
  for the listed hardware and builds.

[B2 SIMD dispatch](b2-simd-report.md)

### B3 · O1 Stokes rotation

- **Deviation from plan location.** The 366-hit cost belongs to
  `Eyebox::accumulate` point-hit deposition. The polygon path already rotates
  once per beam and touches each bin once, so it was left as is. The new
  nearest-bin path groups consecutive hits with the same direction and bin.
  Energy and S0 are bit-identical. S1–S3 agreed within 4.9e-17 of S0.
- **Coverage.** Cloud-in-cell has no speedup. Gains depend on run length.
  When every hit changes direction, the deposit costs 4.4–6.2 times the scalar
  one ([F7](f7-measurements-report.md)). One 366-hit fixture was timed. Scalar timings were
  typically 0–5% slower; the report could not separate that from noise or code
  placement.
- **Timing gate, closed 2026-12-24.** Three loaded-machine paired ratios were
  0.70, 0.69 and 0.74. On a quiet machine the release code took 4.02 µs against
  6.13 µs, paired 0.656–0.660, within 3 % of the 3.92 µs reference.

[O1 Stokes deposit](o1-stokes-report.md)

## C1–C3 · Coverage, hygiene and release

- **C1 differential and hero coverage.** The isolated production change added
  Rust hero/Split per-companion footprints and an eyebox map. The
  [Python bindings](f6-python-ghosts-assemblies-report.md) landed on 2026-12-24. The new L4 coverage used a curved plate and a
  sequential even asphere; the planar H2/10⁷ benchmark remains a separate
  reference. The asphere estimator agreed with RayTubes to 1.82% RMS and
  3.04% maximum under its explicit 2.5%/4% gate, while direct finite
  differences agreed to 2.1e-9 at the reported step. The looser discrepancy
  is in the estimator comparison on that fixture.
- **C1 benchmark and M3 follow-up.** The hero N = 2/4/8 sweep was on a shallow
  free-space detector, with a load-sensitive N = 8 timing. The new hero,
  curved/aspheric and roof timings were taken during shared-machine activity.
  A quiet repeat on 2026-12-24 settled the roof timings. The hero sweep was
  repeated on a coated cascade ([F7](f7-measurements-report.md)). The
  4096-seed M3 2-D plate check settled the earlier 2.90 SE concern for the
  tested case; the maximum was 1.61 SE. Retain the lower-seed regression
  and rerun the higher-seed gate when M3 changes. The older hero report
  described a refusal that C1 removed; it is now marked as replaced. (The
  L4 report does not describe that refusal, although this item once said
  so.)
- **C2 cleanup.** The Rust-only `PupilSampling` alias was removed and its sole
  caller migrated. Python already exposed `PupilPattern`, so no Python
  deprecation was needed. The viewer colour and coating-side notes were
  corrected. The worker did not run the full suite on its shared checkout.
  The proposed `results.md` alias-row correction is already applied.
- **C3 release.** PyPI publishing still requires the owner's explicit go-ahead.
  Native PGO CI and the published package are separate milestones.

[C1 coverage](c1-coverage-report.md) ·
[historical hero report](hero-wavelengths-report.md) ·
[historical L4 report](l4-differentials-report.md) ·
[C2 cleanup](c2-cleanup-report.md) ·
[coating-side report](coating-side-report.md)

## Shared acceptance and documentation follow-ups

- **Release gate, 2026-12-24 (`e04dbd42`, Windows x86-64).** The full workspace
  run passed 1,469 tests with 0 failures and 88 ignored. Formatting, Clippy,
  strict rustdoc, `taffeta-py` and the viewer check passed, and a local wheel
  passed 140 Python tests and `mypy --strict`. The four failures below were outdated expectations:
  a negative gap is a virtual one, `face_contact` makes a part coaxial, a bare
  id in `light_path` is the whole part, and a Zemax file with its gap along the
  folded axis is reported. The tests now check those rules. No engine code
  changed. Linux and macOS were not run. The next two entries record the state
  before this gate.
- **Workspace gate at the merge.** All 64 tests in the six focused integration
  targets passed, along with formatting. The locked full workspace run ended
  with the four known baseline failures below. Worker reports reproduce the
  same failures at `14c503c2` and record their individual test scopes.
  - `taffeta` lib · `document::tests::an_off_axis_instance_keeps_its_place`
  - `taffeta` import · `a_fold_mirror_and_its_break_fold_the_axis`
  - `taffeta` phase7 · `mangin_mirror_focuses_and_its_return_leg_is_exported`
  - `taffeta-seq` model · `validation_rejects_a_malformed_prescription`
- **Strict rustdoc.** A7 and T2–T4 reports identify pre-existing documentation
  warnings, including a bare URL in `taffeta-materials/src/dispersion.rs`
  and private-item links in `anamorphic.rs`, `prism_optics.rs` and
  `spectro.rs`. Worker-scoped Clippy, Python compilation and viewer checks
  are recorded in the individual reports. They do not constitute a fresh
  all-platform release gate at the merge.
- **Results and design updates.** `results.md` §5.30–§5.33 and §6 now carry D1,
  O1, T1–T4, ghosts and P3 with their scope and caveats, and the design wording
  for D1, O1 and A7 is updated. The form-A rule stays parabolic for 0.2.x.
- **Related planned work without a worker handoff here.** [A8 export](a8-export-report.md)
  landed on 2026-12-24, and [STEP](step-export-report.md) after it. B4's wide BVH and B5's
  tube raster are [done](wide-bvh-report.md) since 2026-12-24. The T7b drawing sheet waits
  for the ISO texts. The
  reflective-array M1b redesign and P4 concave solids remain demand-driven.

[workspace gate and A7 results](ghost-analysis-report.md#gate) ·
[T2–T4 gate and proposed amendments](t2-t4-tolerancing-report.md#7-commands) ·
[open items in results](results.md#6-open-targets) ·
[0.2.0 implementation plan](implementation-plan-0.2.0.md)
