# T2 to T4 tolerancing report (0.2.0 Wave 3)

- Date: 2026-12-24
- Base commit: `14c503c2`
- Scope: `docs/implementation-plan-0.2.0.md` A6 T2 to T4 and
  `docs/plan-2026-12.md` §"Monte Carlo manufacturing tolerances from ISO 10110".
  Python bindings (T5), inverse tolerancing (T6) and drawings (T7) are not
  included.

> **2026-12-24:** figures here that use pseudo-random points were taken before those
> points got their own seed domain. The same seeds now give slightly different numbers.
> Old and new values are in the [small-items report](followup-small-items-report.md), item a.

## 1. Result

`taffeta::tolerance` reads the ISO 10110 numbers of a Format 1 component or
assembly, builds random versions of the system, and reports percentiles and
yield with confidence intervals.

- Single-error changes of a Cooke triplet match Optiland to 1e-13 mm, and to
  2.8e-9 mm for a tilt of the stop surface. The plan asked for 5 %. This uses
  the same curvature change for power; section 6 gives the difference in how the
  two programs define it.
- Nine Monte Carlo percentiles agree with an independent Optiland run within
  their 95 % intervals.
- At 10 % of the callouts, the Monte Carlo spread matches the RSS prediction
  within 0.4 %. The plan asked for 10 %.
- The triplet's yield is 0.780, with a 95 % interval of 0.767 to 0.792.
- The comparison exposed a defect in the T1 hooks: an error on the first
  surface also tilted the object. It is fixed (section 3).
- Sobol meets the twofold sampling target on the 15-dimension Cooke case.
  The 27- and 39-dimension cases measured variance ratios from 1.8 to 3.6.

## 2. What landed

New modules in `crates/taffeta/src/tolerance/`:

| File | Contents |
|---|---|
| `model.rs` | `ToleranceModel`, `Tolerance`, `ToleranceFinding`, `ToleranceOptions` |
| `distribution.rs` | truncated normal (default, limit at 2σ), uniform, parabolic |
| `shape.rs` | curvature changes, and Zernike heights measured on a grid |
| `metric.rs` | metrics, `Compensator`, `BackFocus::{Paraxial, Best}`, `NoCompensation` |
| `sensitivity.rs` | one error at a time, ranking, RSS prediction |
| `monte_carlo.rs` | `MonteCarlo`, single-trial rebuild, yields |
| `statistics.rs` | Wilson and order-statistic intervals |

Changes to existing code:

- `AssemblyBuild::faces` (`document.rs`) names the part and surface behind each
  row. The mapping needs it to find a callout's rows.
- `ResolvedSystem::object_frame` (`taffeta-seq`) is the fix in section 3.
- `rayon`, already a workspace dependency, is now used by the `taffeta` crate.

Also new: `crates/taffeta/tests/tolerance.rs` (22 tests),
`crates/taffeta/examples/tolerancing.rs`, and one test in
`crates/taffeta-seq/tests/t1_perturbation.rs`.

### Mapping

| Callout | Sampled as |
|---|---|
| `radius_mm` | 1/(R + ΔR); a flat surface gives a finding |
| Form A | Δc = 8·ΔPV/D², D the clear aperture or a centred circular test area |
| Form B | astigmatism at a random orientation; two other shapes are opt-in |
| Form C | primary spherical, Noll 11 |
| `rms_t/i/a_nm` | the same shapes, scaled to RMS; nested values share the total |
| `centering` | tilt evenly over a disc; an asphere also gets an independent decenter |
| `to_next_mm`, `center_thickness_mm` | the gaps that change when the document is placed again |
| `delta_n`, `delta_vd_pct` | `ShiftedMaterial`, per element or per glass |

Every other callout gives a `ToleranceFinding`. Its kind says whether the
callout has no rule, moves no ray, is counted elsewhere, has no effect, is
approximated, or is a check. The Format 1 tolerance structs for surfaces, form,
centering, components, instances, interfaces and bulk glass are matched field by
field, so a new field in one of them stops the build until it is handled.

### Double counting

| Stated together | Sampled |
|---|---|
| Radius and power on one surface | radius |
| Peak-to-valley and RMS form | peak-to-valley |
| Fringes and nm for one height | nm |
| Tilt and decenter on a sphere | tilt |
| `to_next_mm` and `center_thickness_mm` on a singlet | `to_next_mm` |
| Glass tolerance on the part and on the gap | the gap's |

### Sampling

- Trial *i* depends only on the seed, the number of batches and *i*. It can be
  rebuilt alone with `MonteCarloRun::trial`.
- Past 32 dimensions a sensitivity pass runs first. The tolerances it ranks
  highest get the Sobol points and the rest are pseudo-random.
- A build that cannot be measured counts as a failure in the yield and as the
  worst value in the percentiles.
- All builds use the same 128 pupil points. The first version used a hexapolar
  pattern, whose outer ring lies on the stop's rim. All 36 of its rays were
  blocked, and a small error could have let some through and made a metric jump.

## 3. Defect found in T1

`Launcher` measured fields and launch planes in the first surface's frame,
including its local break. A centering error on the first surface therefore
turned the object with it.

- **Effect:** the spot change for a 1′ tilt of the triplet's first surface was
  wrong by up to 3.5e-6 mm, on a change of 9.5e-5 mm. A boresight would also
  have gained a false shift of about f·θ.
- **Fix:** `ResolvedSystem::object_frame` is the first row's frame before its
  local break. A designed `break_before` behaves as it did.
- **Test:** `an_error_on_the_first_surface_does_not_move_the_object` failed
  before the fix and passes now.

## 4. Verification

| Check | Measured |
|---|---|
| Form B, astigmatism, PV over D | 273.032 nm for a 273.035 nm callout |
| Form B, half astigmatism and half spherical | 273.033 nm |
| Form B, Noll 5 to 11 | 273.453 nm (+0.15 %) |
| Form C, PV over D | 136.511 nm for 136.518 nm |
| RMS shares of 18, 24 and 40 nm | 18.000, 23.997 and 40.301 nm |
| Form A, PV over D (R = 100, D = 20 mm) | 825.29 nm for 819.11 nm (+0.75 %, section 6) |
| EFL change for 4 fringes of power | equal to the thick-lens formula within 1e-9 mm |
| Zero error | nominal metrics bit for bit |
| Datum surface | no tolerance, one finding |
| Tilt σ on a sphere | centre of curvature moves R·sin σ within 1e-12 mm |
| Thickness, second lens in face contact | the second lens moves with it |
| Thickness, second lens with its own frame | the air gap absorbs it |
| 1, 3 and 8 threads | identical results, every trial |
| Paraxial compensator | follows the focus within 1e-10 mm |
| Best focus | no worse than any of 81 positions around it, for spot and MTF |

Form heights are measured on a polar grid of 150 by 500 points that shares no
radius with the grid the model scales on.

### Against Optiland

The case is the `cooke_triplet_50mm` preset stopped down to a 4 mm stop radius,
with these tolerances on every lens:

- power 3 fringes and irregularity 0.5 fringe on each surface;
- tilt 1′ on each surface, against the cylinder;
- thickness ±0.03 mm, index ±0.0005 and Abbe number ±0.5 %.

Both programs trace the same pupil points at the d line and block rays at the
same clear apertures. The largest difference in the change of three metrics
(focal length, axial spot, 5° spot), over both limits:

| Error | Focal length, mm | Spot, mm |
|---|---|---|
| Thickness | 7e-15 | 8e-16 |
| Power, same Δc | 2e-14 | 1e-15 |
| Irregularity | 0 | 9e-16 |
| Index | 1e-14 | 1e-15 |
| Tilt | 0 | 2.8e-9 |

The tilt difference comes only from the stop surface. It is the same for both
signs and both axes, so it is a second-order term. Its size fits a pupil radius
scaled by the cosine of the tilt, but I did not trace it to a line of either
program. Twelve of these changes are kept as constants in the test suite.

For the Monte Carlo comparison, a separate script drew 1000 builds with numpy
and traced them in Optiland. Taffeta ran 4096. No compensator was used, and the
Abbe number was left out of the script because it does nothing at the d line.

| Metric | Percentile | Optiland | Taffeta |
|---|---|---|---|
| Focal length, mm | 50 | 50.0017 [49.9927, 50.0089] | 50.0021 [49.9990, 50.0055] |
| | 90 | 50.1230 [50.1149, 50.1318] | 50.1148 [50.1097, 50.1202] |
| | 98 | 50.1881 [50.1766, 50.2098] | 50.1816 [50.1709, 50.1899] |
| Axial spot, µm | 50 | 23.50 [23.01, 23.95] | 23.45 [23.22, 23.71] |
| | 90 | 31.99 [31.03, 32.68] | 31.80 [31.48, 32.08] |
| | 98 | 35.73 [35.35, 37.71] | 36.19 [35.79, 36.87] |
| 5° spot, µm | 50 | 24.28 [23.86, 24.83] | 24.31 [24.10, 24.53] |
| | 90 | 32.88 [31.98, 33.61] | 32.71 [32.37, 33.04] |
| | 98 | 36.93 [36.49, 38.69] | 37.31 [36.76, 37.81] |

## 5. Measured results

RMS wavefront at the d line, same triplet. The model has 27 tolerances and
39 dimensions. All runs use 4096 trials.

### RSS against Monte Carlo at 5°, paraxial refocus

| Scale | Monte Carlo mean ± sd, waves | RSS mean ± sd, waves |
|---|---|---|
| 10 % | 0.646747 ± 0.001774 | 0.646742 ± 0.001781 |
| 100 % | 0.647831 ± 0.017684 | 0.647794 ± 0.017801 |

### Yield

The requirement is at most 0.15 waves on axis and 0.26 waves at 5°. I chose the
limits so that the yield is neither 0 nor 1; they are not a specification.

| Compensator | Yield [95 %] | On axis: nominal, 90th percentile | At 5°: nominal, 90th percentile |
|---|---|---|---|
| none | 0.007 [0.005, 0.010] | 0.580, 0.858 | 0.647, 0.917 |
| paraxial | 0.000 [0.000, 0.001] | 0.580, 0.597 | 0.647, 0.671 |
| best axial wavefront | 0.780 [0.767, 0.792] | 0.140, 0.151 | 0.239, 0.263 |

The nominal design is not at its best focus when its image is at the paraxial
one, so the paraxial compensator holds the defocus and fails these limits. The
standard error of the best-focus yield from the spread between scrambles is
0.0027.

### Largest contributors at 5°, paraxial refocus

| Change, waves | Callout |
|---|---|
| 0.0161 | tilt, second lens, front |
| 0.0156 | tilt, third lens, rear |
| 0.0132 | power, third lens, rear |
| 0.0129 | power, second lens, rear |
| 0.0127 | power, second lens, front |

### Sobol against pseudo-random points

Spread of the 90th percentile at 5° over 64 seeds. The variance ratio is how
many times more pseudo-random trials the same spread takes. Its own standard
error is about 25 %.

| Dimensions | 128 trials | 256 trials | 512 trials |
|---|---|---|---|
| 15 | 4.12 | 3.13 | 3.81 |
| 27 | 1.8 | 1.9 | 2.3 |
| 39 (32 Sobol) | 2.0 | 3.3 | 3.6 |

The 15-dimension case uses the same Cooke prescription with surface power,
thickness, index and Abbe-number errors. Its 90th-percentile standard deviation
was 0.001121 waves with 128 Sobol trials versus 0.001462 waves with 256
pseudo-random trials, and 0.000827 with 256 Sobol trials versus 0.001017
with 512 pseudo-random trials. This meets the plan's twofold trial-count
target for this case.

Reproduce with
`cargo run --release -p taffeta --example tolerancing --locked --offline -- --sobol-15`.

### Cost

Two wavefront metrics per trial with the paraxial compensator, one thread:

| Case | Time per trial |
|---|---|
| Without irregularity | 133 µs |
| With irregularity on all six surfaces | 755 µs |

On all 32 threads the run with irregularity makes about 10,600 trials per second
with the paraxial compensator and 710 with the best-focus search.

## 6. Limitations

- **Interval assumptions.** The Wilson yield interval and pooled
  order-statistic percentile intervals assume independent trials. For
  scrambled Sobol runs these are nominal reference intervals. The yield
  estimate also reports a standard error from independent scrambles.

- **Power on steep surfaces.** The plan's Δc = 8·ΔPV/D² is a parabola's height.
  The axial sag it gives is larger than the callout: by 0.75 % at R = 100,
  D = 20 mm, and by 11 % on the triplet's last surface (R = 16.4, D = 12 mm).
  Optiland uses the exact axial sag there. An interferometer measures along the
  normal, where the parabola is closer. I kept the plan's formula, and the
  owner confirmed it for 0.2.x on 2026-12-24.
- **Paraxial refocus** does not see irregularity. Use `BackFocus::Best` when
  form errors matter.
- **Not sampled:** mounting errors of parts, cement wedge and bond thickness,
  wavefront and slope callouts, lot variation, and the ISO 10110-11 defaults.
  Each gives a finding.
- **Datums:** a datum surface that has a centering error of its own is treated
  as nominal, with a finding. Format 1 has no seating-face datum.
- **Test areas** other than one centred circle leave the form unsampled, with a
  finding.
- **A thickness that moves a surface sideways** is not sampled, with a finding.
- **Shapes without a single curvature** (biconic, toroidal, roof, axicon,
  Fresnel) take no radius or power tolerance.
- **The Wilson interval** treats trials as independent. For Sobol points it is
  usually too wide. The standard error between scrambles is reported next to it.
- **Vignetting:** a metric uses the rays that get through. `Measured::transmitted`
  gives the smallest share, but a drop does not fail a build by itself.

## 7. Commands

```text
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps
cargo run --release -p taffeta --example tolerancing
```

| Check | Result |
|---|---|
| Format | clean |
| Clippy, whole workspace | clean |
| Tests, default members | 1439 passed, 4 failed, 86 ignored |
| Documentation with warnings denied | fails on existing links, none in the new modules |

I ran the tests per crate with `--no-fail-fast`, because the first failure hides
the suites after it. The Python crate's tests were not run.

**The four failures are not from this change.** They fail with the same messages
in a clean export of `14c503c2`, and I left them alone:

- `an_off_axis_instance_keeps_its_place` (`taffeta`, unit test): expects a lens in
  face contact to ignore the first lens's sideways offset; it now follows it.
- `a_fold_mirror_and_its_break_fold_the_axis` (`taffeta`, `import`)
- `mangin_mirror_focuses_and_its_return_leg_is_exported` (`taffeta`, `phase7`)
- `validation_rejects_a_malformed_prescription` (`taffeta-seq`, `model`)

The documentation errors are a bare URL in `taffeta-materials` and links to
private items in `anamorphic.rs`, `prism_optics.rs` and `spectro.rs`.

The Optiland scripts ran from a scratch environment outside the repository and
are not part of this change. The example prints every number they need: the
prescription, the pupil points and the single-error changes.

## 8. Proposed changes to shared documents

I did not edit these.

- **`docs/implementation-plan-0.2.0.md`, A6:** mark T2 to T4 as implemented and
  link this report.
- **`docs/plan-2026-12.md`, form A:** decide whether power is a parabola's height
  (as now) or the exact axial sag (as in Optiland), and say so.
- **`docs/plan-2026-12.md`, *Sampling*:** say that the common pupil points must
  stay off the stop's rim.
- **`docs/plan-2026-12.md`, *Targets*:** record the measured Sobol factor of 1.8
  to 3.6 at 27 and 39 dimensions, and the twofold trial-count result at 15 dimensions.
- **`docs/t1-perturbation-report.md`:** note that an error on the first surface
  moved the object until this change.
- **`docs/results.md`:** add these rows.

| Quantity | Value | Tolerance | Test |
|---|---|---|---|
| Cooke single-error changes against Optiland | 12 cases, 3 metrics | 1e-11 mm | `single_errors_change_the_triplet_as_optiland_says` |
| Form PV and RMS over D against the callout | within 0.15 % for B and C, 0.8 % for A | 0.5 %, 0.8 % | `form_errors_have_the_height_the_callout_states` |
| Monte Carlo spread against RSS at 10 % | 1.2 % at 512 trials | 10 % | `small_tolerances_add_up_as_the_sensitivities_predict` |
| Cooke yield, 256 trials | 0.738 [0.681, 0.788] | interval | `the_cooke_yield_carries_an_interval` |
