# taffeta-seq — sequential ray tracer, first milestone

Report of the `taffeta-seq` port (area `seq`, `collect/seq/MANIFEST.md`).
Everything below is inside `crates/taffeta-seq/`; no other crate, the root
`Cargo.toml`, `Cargo.lock`, `collect/` or `NOTICE.md` was touched, and nothing
is committed.

Revised in a later tidy-up pass: the reference catalogues come from
`taffeta-materials`' presets instead of hand-written fits (§2, §7), the
clear-aperture footprint solve arrived (§2 "Clear apertures"), and Optiland's
Tutorial 3d was traced from its own vendored recipe to settle the 0.03120 mm
question (§2 "The Optiland Cooke triplet"). Every number already recorded here
still passes.

## 1. Modules and public API

| Module | What it is |
|---|---|---|
| `lib.rs` | crate root: module map, re-exports, a runnable example doc test |
| `error.rs` | `SeqError` (`thiserror`) with `From<taffeta_core::Error>`, `Result` |
| `system.rs` | the model: `ClearAperture` (fixed or footprint-solved), `Conjugate`, `SurfaceAction`, `SeqSurface`, `SequentialSystem` (`validate`, `frames`, `resolve`, `with_solved_apertures`, `semi_diameters_mm`), `ResolvedSurface`, `ResolvedSystem` |
| `trace.rs` | the real trace loop: `BlockReason`, `SurfaceRecord`, `TraceResult`, `trace`, `trace_through` |
| `paraxial.rs` | `ParaxialSurface`, `ParaxialSystem` (y–nu trace, `abcd`, `efl`, `bfl`, `focus_distance_from`, `magnification`, `entrance_pupil`, `entrance_pupil_position`, `exit_pupil`, `f_number`, `working_f_number`, `marginal_launch_height`, `marginal_states`, `chief_ray`, `paraxial_image_height`, `properties`), `PupilSize`, `ParaxialProperties` |
| `abcd.rs` | `free_space`, `thin_lens`, `refracting_surface`, `mirror`, `keplerian_telescope` (tpt, kept; mirror sign adapted to core) |
| `field.rs` | `Field` (angle / object height), `FieldGroup`, `Pupil` (normalized), `direction_from_angles` |
| `aiming.rs` | `AimingMode`, `AimPath`, `AimOutcome`, `Launcher` (`launch`, `aim`, `trace`, pupil radius override, pupil position, tolerance, iteration cap, multi-start switch, `is_telecentric_object_space`) |
| `footprint.rs` | the clear-aperture solve: `FOOTPRINT_RING_SAMPLES`, `SemiDiameterSolve` (with `elliptical`), `SequentialSystem::solve_semi_diameters`; circular apertures where the footprint is round, `ApertureShape::Elliptical` where it is not |
| `analysis/mod.rs` | module map and re-exports |
| `analysis/sampling.rs` | `PupilPattern` (hexapolar, rectangular, cross), `FanAxis`, fan points |
| `analysis/spot.rs` | `SpotDiagram`, `SpotPoint`, `RayFan`, `FanPoint`, `statistics` (centroid, RMS, geometric radius) |
| `analysis/opd.rs` | `Wavefront`, `PupilSample`, `OpdFan`: OPD against the chief ray with a reference sphere at the exit pupil, wavefront RMS/PV |
| `analysis/polarized.rs` | `PolarizedPupilPoint`, `PolarizedPupilMap`: power, diattenuation, retardance *and* signed retardance per pupil sample |
| `builder.rs` | `Row` (with `solve_semi_diameter`), `MediumSpec`, `SystemBuilder` (radius, thickness, material, semi-diameter, conic, mirror flag, tilt/decenter) |
| `presets.rs` | `plano_convex`, `cooke_triplet_50mm`, `double_gauss_100mm` |

Units are millimetres, nanometres and `f64` throughout; vectors are
`taffeta_core::{Vec3, Vec2}`. Every trace takes its wavelength, and every index
comes from the surface's `Arc<dyn Material>` at that wavelength, so one resolved
system serves any number of wavelengths. `missing_docs` is satisfied: clippy
reports zero warnings for `--all-targets`.

## 2. Tests

`cargo test -p taffeta-seq`: **117 tests in 15 targets, all passing, 1 ignored**
(51 lib, 65 integration across 13 test files, 1 doc test) when last measured; the
lib total keeps growing as `system.rs`, `builder.rs`, `trace.rs` and `paraxial.rs`
are changed in parallel, so the integration figure is the stable one. The
robustness pass of Phase C added nine more: one integration test in
`tests/aiming.rs` (the fisheye), the four of the new `tests/telecentric.rs`,
three in `tests/footprint.rs` (round, stretched, containment) and one unit test
in `src/analysis/polarized.rs`. The
off-axis pass below added one integration test to `tests/optiland_cooke.rs` (3 →
4) and `crates/taffeta-seq/docs/optiland_cooke_oracle.py`, the Optiland script the
cross-check numbers come from. `cargo clippy -p taffeta-seq --all-targets` is
still clean.

| Gate (task) | Test | Measured |
|---|---|---|
| Cooke triplet EFL = 50.002 ± 0.01 | `tests/paraxial_reference.rs` | **50.001378 mm** |
| Double Gauss EFL 100.2, BFL 61.418 | same | **100.207237 mm**, **61.420024 mm** |
| ABCD ≡ y–nu trace, det = n₁/n₂ | same | 1e-14 / 1e-12 |
| published glass indices and Abbe numbers | same | N-SF5, S-LAM3, S-BAH11, F2 within 2e-5 |
| paraxial vs real EFL, 1e-6 relative | `tests/paraxial_vs_real.rs` | 50.668088576741 vs 50.668088576457 mm, **5.6e-12 relative** |
| plano-convex ≈ 100 mm vs analytic thick lens | same | **100.000000000000 mm** (1e-9), BFL 97.363 mm = R/(n−1) − d/n |
| object-space index ≠ 1 | same | immersed surface EFL **425.000000** mm = n′R/(n′−n), air 121.43 mm |
| finite conjugate 1:1 | same | magnification −1 within 0.02, image 200 mm |
| 45° mirror → +y, image where expected | `tests/mirrors.rs` | image vertex (0, 20, 10) mm, OPL 35 mm, both 1e-12 |
| spherical mirror f = R/2 | same | EFL = BFL = 50 / 25 mm to 1e-9; real rays on axis < 2e-3 mm |
| normal-incidence fold | same | image at z = −50 mm, axis +z → −z |
| paraboloid free of spherical aberration | same | ray miss < 1e-9 mm at 1, 5, 9 mm |
| break + reversed break is the identity | same | 1e-12 in frames and in hit points/directions |
| decentred element returns to the parent frame | same | 1e-12 |
| tilted parallel plate: no turn, analytic shift | same | direction unchanged to 1e-12, shift matched to 1e-9 |
| TIR prism reflects and counts 1 TIR | `tests/prism.rs` | 1 TIR, 45.000000000° incidence, n stays 1.5, OPL = 1.5·25 mm |
| the same face transmits at n = 1.2 | same | 0 TIR, leaves into air |
| vignetted ray keeps its partial path | same | `Aperture { surface: 0 }`, 1 record, OPL 5 mm |
| diffractive lens focuses at its design f | `tests/diffractive.rs` | EFL 100 mm to 1e-9; the parabolic-profile residual `r − f·tan(asin r/f)` matched to 1e-12 at 1/4/8 mm |
| grating equation angles | same | order 0 → 0°, order 1 at 500 nm on 1 µm → 30.000000° (1e-12) |
| evanescent order blocks | same | `Evanescent { surface: 0 }`, no branch |
| efficiency table | same | throughput 0.7 exactly, design order 1 |
| OPD additivity | `tests/opd.rs` | Σ per-surface = total to 1e-12; glass adds optical path |
| paraboloid on-axis OPD < 1e-6 waves | same | **RMS 5.75e-12 waves, PV 1.21e-11 waves** |
| a sphere must aberrate, and grow with the pupil | same | 0.110865 waves (r = 5 mm) → 1.160316 waves (r = 9 mm), the r⁴ law |
| off-axis OPD referred to the chief ray | same | chief sample 0 to 1e-9, finite RMS |
| aimed chief ray hits the stop centre < 1e-9 mm | `tests/aiming.rs` | 0, **6.0e-10**, 1.0e-12, 6.1e-13 mm at 0/5/10/(3,8)° |
| aimed pupil rays hit their stop point | same | 1.6e-11 … 4.9e-13 mm (7 field/pupil pairs) |
| paraxial aiming really misses the stop | same | **0.079761 mm** miss vs 9.3e-12 mm for real aiming (15°) |
| finite object aims by direction | same | 1.5e-15 … 8.8e-11 mm |
| fisheye half field 0–60° on the direct path | same | **1 / 4 / 5 / 9** iterations, residuals 0 / 2.45e-10 / 6.92e-11 / 9.75e-12 mm, `AimPath::Newton` |
| fisheye 70° and 80° need the fallback | same | without it 25 iterations and no stop hit at all; with it `AimPath::MultiStart { index: 13 }` in 6 and 4 iterations, residuals **1.02e-11** and **8.08e-10 mm** |
| telecentric chief rays leave the object parallel | `tests/telecentric.rs` | slopes 8.8e-18 / 2.2e-17 / 1.3e-17 at object heights 2 / 5 / −3 mm (< 1e-12); the pupil radius is the stop's 2 mm |
| telecentric relay image height | same | hand m = −f₂/f₁ = **−1.9933110367893**; paraxial **−3.9866220735786 / −9.9665551839465 / 5.9799331103679 mm** at h = 2 / 5 / −3 (1e-12), real rays to 0.08 % (−3.9865292958587 / −9.9587945261824 / 5.9798542134895 mm) |
| telecentric pupil points land on the stop | same | 1e-9 mm or better over six field/pupil pairs |
| Cooke on-axis spot RMS at 587.6 nm + cross-check | `tests/spot.rs` | **0.010743470 mm**, geo 0.015937347 mm |
| the same triplet with the dispersive N-SK16 preset | same | RMS **0.010743745 mm**, geo 0.015937765 mm; EFL F 50.043970, d 50.001386, C 50.019852 mm; F−C spot spread at 5° **0.002976 mm** (constant-index model: 0.091493) |
| independent cross-check | `tests/cross_check.rs` | engine vs from-scratch tracer: EFL **50.001377893984** both, ENP **7.340192719296** both, RMS **0.010743470205** both, max radius **0.015937346673** both (1e-12) |
| spot/fan behaviour, multi-wavelength | `tests/spot.rs` | centroid = paraxial image height (8.7636 vs 8.7361 mm at 10°); EFL F 51.747091, d 50.001378, C 49.310422 mm; odd-symmetric axial fan |
| model, builder, block reasons | `tests/model.rs` | rows/vertices (0, 4, 99 mm), mirror fold, unknown glass with suggestion, invalid rows, absorb, miss, conjugate mismatch |
| singlet sized to its marginal-ray height | `src/footprint.rs` unit tests | back surface **4.999995 mm** for a 5 mm stop (1e-4 of the hand value) |
| off-axis ring dominates the footprint | same | 2.0 mm axial → **4.304817 mm** at a 10° field = 2 + 20·tan(asin(sin 10°/n)) |
| margin scales, fixed rows untouched, clipping reported | same | 1.1× exactly to 1e-12; a pinned 1 mm row stays 1 mm with `blocked > 0`; a solved stop, an empty field list, a margin < 1 and a wrong-conjugate field are refused |
| Cooke triplet footprint | `tests/footprint.rs` | **8.876160 / 8.401399 / 6.617531 / (stop 6) / 6.561293 / 7.039324 mm** for fields 0°/5°/10° at the d line, 51 rays, 0 blocked; every row needs more than tpt's 6 mm (front surface +47.9%) |
| an elliptical aperture where the footprint is stretched | same | the front surface **8.125133 × 8.876160 mm** (0.9154 of the meridian), four of the six sized rows elliptical, the stop and the image plane circular; a round on-axis footprint in a singlet stays `Circular` with the radius the report quotes |
| every footprint point inside the solved apertures | same | 256 stop-edge points plus four inner rings, three fields, through the solved Cooke: **5280 hits, 0 outside** `Aperture::contains` (the measured circle needed 8.876 mm and the ellipse 8.125 mm across the page) |
| a detector sized by the solve | same | 10° field → image-plane semi-diameter **8.820278 mm** |
| Optiland Tutorial 3d on-axis RMS | `tests/optiland_cooke.rs` | **0.031203 mm** at 587.6 nm (published 0.03120), 0.030881 (0.03072), 0.033474 (0.03341); 127/127 rays |
| the same with solved clear apertures | same | **0.031203 mm** again, 127/127 rays, stop untouched |
| Optiland Tutorial 3d off-axis RMS | same | **0.022245 mm** at 14° (published 0.02225) and **0.047679 mm** at 20° (0.04768), 127/127 rays each |
| the off-axis chief ray, surface by surface | same | every one of the seven heights within **7e-6 mm** of Optiland's own trace (−2.35954 … 12.30369 mm at 14°, −3.38793 … 18.15980 mm at 20°) |
| a bare stop launches the same beam as a bounded one | same | the 20° chief ray's launch height identical to **1e-12 mm**, and both off-axis RMS values identical to 1e-12, with and without the stop's clear aperture |
| the tutorial's glasses are the presets | same | N-SK16 n_d 1.620410, V_d 60.324 within 2e-5 / 0.5; `SellmeierN::n_sk16` equals Optiland's shipped coefficients |

### The Cooke spot number, honestly

`0.010743470 mm` is the on-axis RMS radius of `presets::cooke_triplet_50mm` — the
**transcribed** prescription, with tpt's uniform 6 mm semi-diameters and the
43.5928 mm image distance — for the tutorial's aperture (entrance pupil diameter
10 mm) at 587.5618 nm. The test fixture pins SK16 to its **d-line constant index**
(`Constant::real("SK16", 1.62041)`), which is what tpt's reference test writes
down and what this number was produced with; `tests/common/mod.rs` now names that
catalogue and `dispersive_catalogue()` for the real N-SK16 Sellmeier preset. The
number is pinned by `tests/cross_check.rs`, a from-scratch tracer (own sphere
intersection, own Snell, own hexapolar sampling, own Sellmeier fit) that agrees to
every printed digit.

Optiland's tutorial reports **0.03120 mm** at 0.588 µm, and that number belongs to
a *different trace of the design*: its own final prescription, its own image
distance and a beam defined by the entrance pupil instead of by the stop's clear
size. With those assumptions it reproduces exactly (next subsection). With the
transcribed prescription and 6 mm rows it cannot: the marginal ray of the
stop-limited beam reaches 6.04 mm at surface 2, so 66 of 127 rays are lost and
filling the stop leaves a *smaller* spot (0.010281 mm), not a larger one.

### The Optiland Cooke triplet at 0.03120 mm

Optiland's sources turn out to be vendored read-only in `Optiland/`, so the
comparison is against its own code rather than against a summary of it. The
tutorial is `docs/examples/Tutorial_3d_Optimization_Case_Study_Cooke_Triplet.ipynb`;
its last cell prints a table of RMS spot radii per field and wavelength, and the
final prescription is the variable table printed by `problem.info()` after the
last optimisation:

    radii (mm)    19.2459  -991.597  -35.6705  23.7161  995.722  -22.5734
    thicknesses    4.0      2.48561    4.0       1.0      4.0     39.0944
    glass          SK16               F2                  SK16

The stop is Optiland's surface 4 (row 3: the back of the F2 element), the
aperture is an `EPDAperture` of 10 mm, the fields are angles of 0°/14°/20°, the
wavelengths 0.4861/0.5876/0.6563 µm, and `SpotDiagram` samples 6 hexapolar rings
(127 rays) and reports `sqrt(mean(x²+y²))` about the chief ray. **Optiland's
sequential surfaces carry no `semi_diameter` at all** — there is no clear-aperture
clipping in that model — so the beam is the full entrance pupil and nothing
vignettes it.

Assumption sets tried, on-axis unless stated, RMS in mm:

| Prescription | Image plane | Aperture / rows | λ (nm) | RMS |
|---|---|---|---|---|
| transcribed | 43.5928 given | EPD 10, 6 mm rows | 587.5618 | 0.010743 |
| transcribed | 43.5928 given | EPD 10, 6 mm rows | 588 | 0.010567 |
| transcribed | 43.5928 given | stop-limited (EPR 7.340), 6 mm rows | 588 | 0.010281 (61/127 rays) |
| transcribed | 43.5928 given | stop-limited, rows solved | 588 | 0.019588 (91/127) |
| transcribed | paraxial focus 44.0462 | EPD 10, 6 mm rows | 587.5618 | 0.031771 |
| transcribed | paraxial focus 44.0462 | EPD 10, 6 mm rows | 588 | 0.032205 |
| tutorial final | 39.0944 given | EPD 10, unbounded | **587.6** | **0.031203** |
| tutorial final | 39.0944 given | EPD 10, unbounded | 486.1 | 0.030881 (published 0.03072) |
| tutorial final | 39.0944 given | EPD 10, unbounded | 656.3 | 0.033474 (published 0.03341) |
| tutorial final | 39.0944 given | EPD 10, rows solved ×1.05 | 587.6 | 0.031203 |
| tutorial final | 39.0944 given | EPD 10, SK16 as a d-line constant | 486.1 | 0.138711 |
| tutorial final | transcribed 43.5928 | EPD 10, unbounded | 587.6 | 0.322370 |
| tutorial final | 39.0944 given | EPD 10, unbounded, **14° / 20° fields** | 587.6 | **0.022245 / 0.047679** |
| tutorial final | 39.0944 given | EPD 10, stop's clear semi 1.05×, off axis | 587.6 | 0.022245 / 0.047679 (identical to 1e-12) |
| tutorial final | 39.0944 given | EPD 10, unbounded, **before the pupil fix** | 587.6 | 0.075153 / 0.135608 |

So the set that reproduces the published number is: **the tutorial's own final
prescription, its printed 39.0944 mm image distance, a 10 mm entrance pupil
filled paraxially, unbounded (or footprint-solved) clear apertures, the 587.6 nm
primary wavelength and 6-ring hexapolar sampling** — 0.031203 mm against 0.03120,
a part in 10⁵. Solved semi-diameters do not move the number (they are sized for
the same bundle, so nothing vignettes), and the two other wavelengths land within
0.5% and 0.2% of their published entries. The d-line-constant crown and the
43.5928 mm plane are both decisively wrong, which is why the transcribed
prescription cannot be made to fit.

**The off-axis fields used to disagree, and the fault was ours.** At 587.6 nm the
same trace gave 0.075153 mm at 14° and 0.135608 mm at 20° where the tutorial
prints 0.02225 and 0.04768 — 3.4× and 2.8×, at every wavelength and on both sides
of the field, with 127/127 rays reaching the image. That was not a convention and
not a stale notebook output: it was the launcher's pupil plane. `Launcher` took
the pupil's axial position out of `ParaxialSystem::entrance_pupil()`, which needs
the stop's **clear semi-diameter** to report a size and returns
`StopWithoutAperture` without one; the launcher swallowed the error (`.ok()`) and
`launch_geometry` fell back to `along = 0.0`, i.e. a pupil plane at the first
surface's vertex. For an infinite conjugate the beam is a collimated bundle at
the field angle, so a pupil plane 9.61 mm too far downstream displaces the whole
off-axis bundle sideways by `tan θ · 9.61 mm` — 2.40 mm at 14° and 3.50 mm at 20°
in this design. On axis `tan θ = 0`, which is exactly why the axial entries
matched to five digits while the off-axis ones were wrong: a laterally shifted
bundle collects coma and astigmatism the unshifted one does not. Optiland's model
has no clear aperture anywhere, so it was always in the failing branch.

The fix is that a pupil's *place* comes from the stop's index alone: new
`ParaxialSystem::entrance_pupil_position()` (the same reverse y–nu trace as
`entrance_pupil`, without the stop radius), `Launcher::pupil_position_mm`, and
`launch_geometry` reading that. `entrance_pupil()` still needs a clear aperture
for the size, which is why `Launcher::entrance_pupil()` stays `None` here while
`Launcher::pupil_position_mm()` is `Some`.

Ground truth was rebuilt in Optiland itself (0.6.3, in a venv outside the repo)
from the notebook's own `Triplet` class, then pointed at the final prescription:
0.030734 / 0.031217 / 0.033423 mm on axis and 0.022238 / 0.047674 mm at the 0.7
and 1.0 fields, i.e. the published table to four decimals, so the model is the
notebook's. Taffeta now gives 0.031203 / 0.022245 / 0.047679. The chief ray
agrees surface by surface to 7e-6 mm, including the 0.062234 mm height where it
crosses the stop at 20° — the physical check that the pupil is in the right
place, since a chief ray launched through the wrong pupil plane misses the stop
by millimetres, not microns.

Two conventions are worth naming, because the numbers depend on them and neither
was changed. (1) The sampled pupil is the **paraxial entrance pupil**, not the
real stop: `AimingMode::RealIterative`, which aims each ray at the actual stop,
samples the pupil aberration away and gives a *smaller* off-axis spot
(0.015890 / 0.039731 mm). Optiland fills the paraxial pupil, so paraxial aiming
is what reproduces its table; the test says so. (2) Both codes put this
system's entrance pupil **inside** the first vertex (`position_mm` −9.608804 mm
in `PupilSize`'s sign convention, `+9.6088` as the `z` Optiland's
`entrance_pupil_axial_position()` returns) — the stop is close enough behind a
converging front element that its object-space image is virtual. That is odd
enough to be worth a look someday, but Taffeta and Optiland agree on it, the
chief ray lands on the stop centre, and changing it would break the match with
the oracle, so it is recorded rather than altered.

### Clear apertures, and how a surface is marked

`SequentialSystem::solve_semi_diameters(&fields, &wavelengths_nm, margin)` traces
the chief ray and a 16-ray ring on the stop edge (aimed at the **real** stop with
`AimingMode::RealIterative`, the pupil radius taken from the design's own paraxial
entrance pupil) for every field and wavelength, and sets each solved surface's
clear semi-diameter to the largest surface-local ray height times `margin`.

A row's `ClearAperture` decides what happens to it:

* `ClearAperture::Fixed` (the default, and what every `Row::semi_diameter` builds)
  is the designer's: the solve never touches it, the trace vignettes at it, and a
  ray it stops is counted in `SemiDiameterSolve::blocked`.
* `ClearAperture::Solved` is the footprint's: `Row::solve_semi_diameter()` builds
  it, or `SeqSurface::with_solved_semi_diameter()`, or
  `SequentialSystem::with_solved_apertures()` to mark every optical row except the
  stop in one call. The solve replaces the surface's aperture outright, so a
  preset's semi-diameter is a starting value at most.

The stop must stay `Fixed` (it defines the pupil the solve launches into; a solved
stop is refused with `SeqError::Analysis`), and `margin` must be at least 1, since
a smaller factor would clip the ray it was computed from. One pass is enough: an
aperture never bends a ray, so the solved rows are traced open and the sizes
written afterwards cannot clip their own footprint. A solved surface that no ray
reaches keeps its aperture and reports `None`.

The image plane is the useful special case: marking the last row `Solved` turns
the detector into "as big as the field needs" —
`tests/footprint.rs::a_solved_image_plane_is_sized_for_the_field` gets 8.820278 mm
for the Cooke triplet at a 10° field where the preset had pinned 20 mm.

## 3. Clippy

`cargo clippy -p taffeta-seq --all-targets` → **0 warnings, 0 errors**
(the earlier `expect()` warnings in the test files were the workspace
`clippy::expect_used` lint; those files now allow it, since a failed expectation
in a test is a failed assertion). `cargo clippy -p taffeta-seq` (lib only) is
also clean, so every public item carries documentation.

## 4. What was adapted from the collected sources

Every adapted file starts with a one-line origin comment.

| Collected file | Used for |
|---|---|
| tpt `geometric/sequential.rs` | the trace-loop shape (`TraceResult`, `BlockReason`, `trace_with`), the `SurfaceAction` switch, the paraxial-surface/`ParaxialSystem` layout, `field_ray`/`rms_spot_radius` ideas → `trace.rs`, `system.rs`, `paraxial.rs`, `analysis/spot.rs` |
| tpt `geometric/abcd.rs` | `abcd.rs`, kept; the mirror element changed sign to match `taffeta_core`'s power |
| tpt `geometric/builder.rs` | the row builder and its error cases → `builder.rs` (mm, mirror/conic/tilt columns) |
| tpt `geometric/presets.rs` | `plano_convex`, `cooke_triplet_50mm`, `double_gauss_100mm` (m → mm) |
| OpticsLab `prescription.rs` | the resolve-to-one-frame-per-surface idea, `ParaxialProperties`, `calculate_paraxial_properties`, `trace_sequential` → `system.rs`, `paraxial.rs`, `trace.rs` |
| OpticsLab `aiming.rs` | the damped Gauss–Newton 2-D aimer (target changed from the estimated entrance pupil to the real stop; polarization dropped) → `aiming.rs` |
| OpticsLab `analysis/spot_fan.rs`, `analysis/wavefront.rs` | pupil patterns, spot metrics, OPD-map/RMS idea → `analysis/sampling.rs`, `spot.rs`, `opd.rs` |
| tpt `design/wavefront.rs` | `hexapolar_grid`, wavefront RMS → `analysis/sampling.rs`, `analysis/opd.rs` |
| tpt `design/tests/{cooke_triplet,double_gauss}_reference.rs` | the two golden prescriptions and their tolerances → `tests/paraxial_reference.rs` |

Not ported (manifest §6 defers them): `differentiable.rs`, multiconfig,
Zernike/PSF/MTF/Seidel/field-curve analysis, `spec.rs` and the ZMX fixtures.

## 5. MANIFEST §3 defects, and how the port fixes them

1. **Mirrors.** `SurfaceAction::Reflect` + core `Reflective`; the axis folds in
   `SequentialSystem::frames` by reflecting the *carried* axis off the surface's
   vertex normal (`snell::reflect`) and continuing through
   `taffeta_core::Frame::folded`, so the thickness after a mirror runs along the
   reflected axis. The paraxial model keeps `n' = n` (unfolded) and takes the
   power from `Surface::paraxial_power`, i.e. `−2nc`, which makes a
   normal-incidence fold and a 45° fold both correct and keeps `det = 1` per
   element. Tests: 45° fold, normal-incidence fold, `f = R/2`, paraboloid.
2. **TIR.** It never aborts: the branch is followed, `total_internal_reflections`
   counts it, and the medium is decided by `BranchKind::crosses()` rather than by
   the declared medium after the surface, so the optical path stays in the glass.
   Test: prism hypotenuse (1 TIR, n = 1.5 before *and* after, OPL 1.5·25 mm).
3. **Diffractive surfaces.** The loop dispatches on the interaction
   (`taffeta_core::interaction::Diffractive`), follows the design order as the
   primary branch, and applies the phase gradient through core's grating
   equation. A non-propagating order yields no branch and becomes
   `BlockReason::Evanescent` instead of an error or a silent TIR. Tests:
   diffractive lens, chromatic defocus, evanescent grating, grating angles,
   efficiency table.
4. **OPD.** `n·t` accumulates per segment *in the medium the ray is actually in*,
   recorded per surface (`segment_mm`, `opl_mm`, `cumulative_opl_mm`) and totalled
   on `TraceResult`. The spot diagram, ray fan, OPD map and wavefront all read
   that one number; nothing recomputes a path length. Tests: additivity, flat
   paraboloid wavefront.
5. **Coordinate breaks.** A break is a stack entry (`SeqSurface::break_before`)
   with `tilt_first` preserved, composed into the frame during resolution, with no
   intersection and no interaction of its own — no `"COORDBRK"` material-name
   string, and re-resolving with different tilts is one call. Tests: break +
   reversed break identity, decentre round-trip, tilted plate.
6. **Paraxial defects.** Object-space index from the object medium; the entrance
   pupil is the paraxial image of the stop in object space (reverse y–nu trace)
   with the EPD from the stop's clear semi-diameter and the unit-parallel-ray
   magnification; the exit pupil is the forward image through the surfaces behind
   the stop; `F/# = EFL/EPD` and working `F/# = 1/(2·NA)`; the marginal ray is the
   one that fills the stop (`marginal_launch_height`); no "detector last surface"
   heuristic (`bfl()` measures from the last surface, `focus_distance_from(i)`
   from any other); mirrors in the trace. Tests: object-index, pupils, plano-convex
   BFL, paraxial-vs-real.
7. **Aperture vs error.** A vignetted ray is recorded (`BlockReason::Aperture`,
   `record.vignetted`, the partial path kept, the interaction still evaluated), as
   are misses, absorptions and evanescent orders; `SeqError` is reserved for
   malformed input. `trace::trace_through` exists for callers that do want a hard
   error.

## 6. Core change proposals (worked around locally)

1. **`Interaction` cannot be interrogated.** `taffeta-seq` carries its own
   `SurfaceAction` and validates it against `Interaction::is_reflective()`, which
   is the only introspectable bit. Proposal: add
   `fn kind(&self) -> InteractionKind` to `taffeta_core::interaction::Interaction`
   (Refract / Reflect / Diffract / ThinLens / Pass / Absorb). That removes the
   shadow enum, makes the `Evanescent` vs `Absorbed` distinction derived rather
   than declared, and lets a *report* name what a surface does.
2. **A ray-dependent fold.** A TIR inside a `Refractive` face reflects the ray but
   not the resolved frames, so a prism whose TIR face must redirect the rest of the
   prescription has to declare that face `Reflective` (how sequential prism models
   are written anyway). A ray-dependent frame chain is non-sequential work, so the
   proposal is documentation: state the convention in
   `taffeta_core::Frame::folded`'s docs. If it must live in core, the signature
   would be `Surface::trace(...) -> Result<(SurfaceHit, Vec<Outgoing>, Frame)>`,
   which I do not recommend.
3. **Undefined indices are silent.** `Material::nk` returns NaN outside a model's
   range by design. `ParaxialSystem::new` checks and reports; the trace path
   propagates the NaN into geometry. Proposal: `Surface::trace` could reject a
   non-finite index with `Error::InvalidParameter` before intersecting.
4. **An explicit surface role** (`SurfaceRole::Image`, `::Stop`, `::Dummy`) would
   replace the "last surface is the image plane" convention that analyses and
   `bfl()` currently share, and would let a preset carry its image plane without
   changing what a back focal distance means.

## 7. Open problems

* **Preset glasses — done.** `taffeta_materials::presets()` now carries N-SK16
  (alias SK16), N-SF5, S-LAM3 and S-BAH11, so no test writes a Sellmeier fit down
  again: `tests/common/mod.rs` builds two catalogues out of the presets, and
  `src/presets.rs`'s own tests use them too. The one remaining hand-pinned index is
  deliberate: `catalogue()` shadows the `SK16` alias with its **d-line constant**
  because the recorded Cooke triplet numbers of §2 were produced with it, and a
  constant index has no chromatic behaviour. The dispersive catalogue keeps the
  preset, and the numbers *it* produces are recorded in `tests/spot.rs`
  (0.010743745 mm on axis at the d line, EFL F 50.043970 / d 50.001386 / C
  50.019852 mm). Nothing recorded changed value.
* **Semi-diameters — done.** `SequentialSystem::solve_semi_diameters` sizes the
  `ClearAperture::Solved` rows from the real marginal and chief rays (§2, "Clear
  apertures"). What is left is policy rather than physics: there is no mechanical
  or edge-thickness constraint on the solved value and no "keep the semi-diameters
  monotone along the beam" tidy-up.
* **Elliptical clear apertures — done.** An obliquely seen surface takes an
  elliptical footprint, so the solve now writes `ApertureShape::Elliptical` where
  the footprint is measurably stretched, instead of a circle of the largest radial
  height. The major semi-axis is the number the report always quoted, so no
  recorded number moved and `Aperture::max_radial_extent` — which the pupil solve
  and the vignetting check read — is unchanged; the minor axis is the largest
  bound the samples support; both carry the margin. On the Cooke triplet at
  0°/5°/10° four of the six sized rows come out elliptical, the front surface
  8.125133 × 8.876160 mm across the page and along the meridian (0.9154); on a
  20 mm plate at 10° the ratio is 0.6947, three quarters of the glass a circle
  asked for. The other two rows stay circular because their footprint is stretched
  by less than the 3 % allowance below, which is the point of the threshold. A
  footprint within a part in a million of round keeps the circular aperture it
  always had, which is what a rotationally symmetric system on axis gets.
  Two things are deliberate about how conservative the ellipse is. The minor axis
  carries a 3 % allowance, because the ring samples the boundary only every 22.5°
  and a smooth boundary bulges outside the chord between two samples by 2 % of its
  own radius (a little more where an ellipse's curvature is tightest); without it
  the ellipse holds the sixteen samples it was fitted to and misses the footprint
  between them by a part in 10⁴ — measured, not assumed. And the finished ellipse
  is checked against every sample before it is written: one that does not contain
  them all falls back to the circle. `tests/footprint.rs` re-traces 256 points on
  the stop edge plus four inner rings through the solved Cooke and asks
  `Aperture::contains` at every hit — 5280 checks, none outside.
  Still policy, not physics: the ellipse is axis-aligned in the surface's local
  frame because `ApertureShape::Elliptical` is, so a footprint whose stretch is
  not along local `x` or `y` gets the axes the samples force rather than a rotated
  ellipse. A non-circular *stop* still scales the paraxial pupil by
  `max_radial_extent`.
* **The tutorial's off-axis spots — done, and it was our bug.** 0.022245 /
  0.047679 mm at the 0.7 and 1.0 fields against the published 0.02225 / 0.04768;
  the 2.8–3.4× excess was a launch that put the entrance pupil at the first
  surface's vertex whenever the stop carried no clear aperture, which displaced
  every off-axis beam sideways by `tan θ` times the 9.61 mm pupil distance and
  left the axial spot untouched. Fixed in `ParaxialSystem::entrance_pupil_position`
  + `Launcher::pupil_position_mm`; §2 has the ground truth, the per-surface chief
  ray comparison and the two conventions the numbers depend on (paraxial rather
  than real-stop pupil sampling, and this design's virtual entrance pupil).
* **A bare stop is only half a stop.** The launcher now aims at the right pupil
  plane with no clear aperture anywhere, but the two things that genuinely need
  the stop's size still refuse without it: `AimingMode::RealIterative`
  (`stop_radius()`) and `ParaxialSystem::f_number`. Both could fall back to a
  caller-supplied EPD rather than an error; left alone, since guessing a stop's
  size silently is worse than saying so.
* **Aiming robustness — done, and it needed doing.** The aimer is still a damped
  Gauss–Newton with a numerical Jacobian, and it still converges in 1–4 iterations
  from the paraxial start for every ordinary system. It now has the multi-start
  fallback the scorecard asked for, on by default: `Launcher::with_multi_start(false)`
  is the old behaviour, which is how the failure stays measurable. The fallback
  starts halve a step along the field's meridional direction (twice also sideways)
  from half of the launch parameter's own scale, and add the straight line at the
  stop point that ignores the surfaces altogether; each start is the same damped
  Gauss–Newton, and `AimOutcome::path` reports which one produced the ray
  (`AimPath::{Paraxial, Newton, MultiStart { index }}`). A start that cannot reach
  the stop contributes nothing — which is exactly what defeats the plain solver in
  a fisheye — so the ladder is there to find a launch that reaches the stop at
  all, and only then to converge.
  The case that proves it is US 10,203,487 B2 Example 1 (a stereographic fisheye,
  f = 1.726 mm, F/2.0, half field 80°, screen 300 mm away), transcribed in
  `tests/aiming.rs` from Optiland's `tests/test_ray_aiming_finite_wide_angle.py`
  with the patent's constant `n_d` indices: 0°/20°/40°/60° converge on the direct
  path in **1 / 4 / 5 / 9** iterations with residuals 0 / 2.45e-10 / 6.92e-11 /
  9.75e-12 mm, unchanged; 70° and 80° defeat the plain solver (25 iterations, no
  residual at all — the paraxial launch misses the front element) and converge
  through fallback start 13 (a 0.043 step, a 128th of the field's own slope) in 6
  and 4 iterations to **1.02e-11** and **8.08e-10 mm**. `Launcher::launch` still
  never fails because of aiming.
  What is still open: the ladder is a fixed geometric sequence, not a bracket and
  bisection on the residual, so a case whose reachable window is narrower than the
  step it lands on would still be reported unconverged rather than solved; and the
  fallback is per-ray, so a whole pupil of wide-field rays pays for the ladder once
  per ray instead of sharing one field calibration.
* **Telecentric object space — done.** When the entrance pupil is at infinity — the
  stop in the back focal plane of the optics in front of it — a pupil coordinate
  cannot be a point on any plane, so the launch is parameterised by the stop
  itself: a pupil coordinate names the stop point, `Launcher::pupil_radius` is the
  stop's own semi-diameter, and `ParaxialSystem::launch_slope_at` solves the
  object-space direction whose paraxial trace crosses the stop plane there. The
  chief ray therefore leaves the object parallel to the axis, and
  `Launcher::is_telecentric_object_space` says when the launcher is in that mode.
  `tests/telecentric.rs` builds a two-lens relay (f₁ = 50.33557046979865 mm,
  f₂ = 100.3344481605351 mm, m = −f₂/f₁ = −1.9933110367893) whose chief rays leave
  the object with slopes of 8.8e-18 and 2.2e-17 for object heights of 2 and 5 mm —
  against the 1e-12 the scorecard asked for — and whose image heights match the
  hand value m·h to 1e-12 paraxially and to 0.08 % as real rays (the relay's own
  spherical aberration). The case that used to be wrong is now right: an entrance
  pupil at infinity was aimed at the first surface's plane, which displaced every
  pupil point by the whole object distance.
* **Signed retardance in the pupil map — done.** `PolarizedPupilPoint` carries
  `signed_retardance` next to `retardance` (W9's `JonesMatrix::signed_retardance` /
  `PolarizedTrace::signed_retardance`, read out about the readout pair's `ŝ` axis),
  and `PolarizedPupilMap` exposes `signed_retardances()` and
  `mean_signed_retardance()` beside the magnitude's. The two are not redundant: a
  half-wave path and its π-shifted twin share the magnitude and differ in the sign,
  and the map is where a coating design reads that. The unit test of
  `analysis/polarized.rs` puts the map on a prism's TIR face, where the incidence is
  51.65° and the split 2.3520114168689 rad: the signed value is that number with a
  sign, inside (−π, π], and it is the same on the mirror-image fold. The mean of the
  signed values is an arithmetic mean of angles and not a size — a map that
  alternates ±δ averages to 0 — which is said where it is defined.
* **Not in this milestone** (by the task): PSF, MTF, Seidel sums, Zernike fitting,
  `serde` support, multiconfig, optimisation/derivatives. Also unmodelled:
  wavelength sets with weights (analyses take one λ at a time) and non-circular
  stops for the paraxial pupil solve (which uses `Aperture::max_radial_extent`).

## 8. Third-order sums and the Zernike fit (Phase C, C4)

Measured at commit `26ce57d` plus the working tree of the Phase C wave. Two new
analyses, `src/analysis/seidel.rs` and `src/analysis/zernike.rs`, exported from
`src/analysis/mod.rs` as `SeidelSums`, `SeidelOptions`, `SeidelTotal`,
`SurfaceSeidel`, `ZernikeBasis`, `ZernikeFit`, `ZernikeOrdering`, `ZernikeTerm`.

### 8.1 Seidel sums: the conventions

1. **Sign and normalisation: Welford's.** `S I = −Σ A²·y·Δ(u/n)` with
   `i = c·y + u`, `A = n·i`, `Δ(u/n) = u′/n′ − u/n`, `H = n(ȳu − yū)`,
   `S II = −Σ A·Ā·y·Δ(u/n)`, `S III = −Σ Ā²·y·Δ(u/n)`, `S IV = H²·Σ φ/(n·n′)`,
   `S V = Σ (Ā/A)(S III + S IV)`. A positive `S I` is undercorrection, and the
   wavefront coefficients follow the textbook factors (`W₀₄₀ = S I/8`,
   `W₁₃₁ = S II/2`, `W₂₂₂ = S III/2`, `W₂₂₀ = (S III + S IV)/4`,
   `W₃₁₁ = S V/2`), which `SeidelSums::wavefront_coefficients` reports.
2. **Optiland 0.6.3 reports the negative of these**, surface by surface, because
   its `_sum_seidels` carries a leading minus sign. The pin is therefore
   `taffeta == −optiland`, per surface and per sum (table 8.2).
3. **The rays.** The marginal ray is the collimated axial bundle at the entrance
   pupil's semi-diameter (`EPD/2`), not the ray that fills the stop — that is
   Optiland's `marginal_ray`, and it is what makes `ρ` the normalised pupil
   coordinate. The chief ray goes through the *centre of the paraxial entrance
   pupil* at the field angle (`y₀ = p·tan θ`, `u₀ = tan θ` at the first vertex),
   i.e. the paraxial chief ray; the real ray then misses the stop's centre by the
   pupil aberration (0.062 mm at 20° on this design), and the paraxial ray is the
   thing the sums must be consistent with.
4. **Units.** All seven sums are mm of wavefront. `W₀₄₀ = S I/8` is checked
   against `Wavefront` itself
   (`a_real_optical_path_difference_has_w040_spherical_aberration`, an f/40
   singlet), where the traced `ρ⁴` coefficient and `W₀₄₀` agree to 1.5e-3.
5. **Aspheres.** A surface adds `Δn·8d` weighted `y⁴ / y³ȳ / y²ȳ² / yȳ³` to
   `S I, S II, S III, S V`, where `b` is the `r⁴` coefficient of the sag,
   `d = b − c³/8` its departure from the sphere of the surface's *paraxial*
   curvature, and `Δn = φ/c` the index step its power implies. That covers a
   conic (`k·c³/8`) and an even asphere whose `A₂` term moves the paraxial
   curvature, and it is Optiland's `_get_conic_term` / `_quartic_coefficient`
   written for the sag so that every geometry is covered. `b` is extracted from
   `Geometry::sag` at three radii with a Richardson step (relative accuracy
   `1e-9`), so no new trait method was needed. A paraboloid then has `S I = 0`
   (`a_paraboloid_has_no_spherical_aberration`).
6. **Mirrors.** The paraxial model's unfolded convention (`n′ = n`,
   `φ = −2nc`), so `S IV` uses `φ/(n·n′) = −2c/n` for a mirror. Optiland 0.6.3
   cannot do mirrors at all here — its marginal ray is not refracted at a
   reflective surface, so every sum comes out `nan` — so mirrors are pinned by
   hand instead: sphere against paraboloid, and `S I = −2n·c³y⁴`.
7. **Chromatic.** `C I = Σ A·y·Δ(δn/n)`, `C II = Σ Ā·y·Δ(δn/n)` with
   `δn = n(short) − n(long)` over the pair in `SeidelOptions::chromatic_nm`
   (F and C lines by default, 486.13 and 656.27 nm). Optiland's `TAchC·n′u′` is
   the same number, and is what table 8.2 pins.

### 8.2 Optiland 0.6.3 against Taffeta, Cooke triplet at 20°, EPD 10 mm, 587.6 nm

Made by `docs/optiland_seidel_zernike_oracle.py`; mm of wavefront.

| sum | Optiland 0.6.3 | Taffeta | rel. diff |
|---|---|---|---|
| S I   | −0.0170963044714 | +0.01709632 | 1.1e-5 |
| S II  | +0.00084599828809 | −0.00084605 | 6.5e-5 |
| S III | +0.00463787311334 | −0.00463762 | 5.5e-5 |
| S IV  | −0.03562847519 | +0.03562906 | 1.6e-5 |
| S V   | +0.0708461934245 | −0.07084645 | 3.6e-6 |
| C I   | +0.000712859153004 | +0.000698240 | 2.1e-2 |
| C II  | −0.00205268190773 | −0.002048852 | 1.9e-3 |

The per-surface rows agree to the same order (printed by
`the_seidel_sums_are_the_negative_of_optiland`, asserted at `2e-5`). The two
chromatic sums are the loosest because they differentiate the indices: SK16 and
N-SK16 are different Sellmeier fits whose *dispersion* differs by about 2 %,
while their `n_d` differs in the seventh digit. That is the tolerance the pin
uses; the difference is the glass, not the algebra.

The Lagrange invariant (`−1.8198511713310117`), the entrance pupil's place
(`−9.60880437` mm) and every marginal and chief height and slope on the seven
planes agree to `1e-6` relative. They are pinned first, because a sum that
agreed while its rays did not would be a coincidence.

### 8.3 The Zernike fit of the OPD

Fringe and Noll orderings, 1-based term numbers, least squares on the
`Wavefront` samples' normalised pupil coordinates. Fringe uses
`number = (1 + (n+|m|)/2)² − 2|m| + (1 − sign m)/2`; Noll reuses
`taffeta_core::geometry::noll_to_nm`, so a coefficient here means the same
surface term as a `Zernike` geometry's. Normalisation is Fringe's (`1`) and
Noll's orthonormal (`√(n+1)` for `m = 0`, `√(2n+2)` otherwise), matching
Optiland: Noll 6 / Fringe 5 = `1/√6` to `1e-3` on a real fit.

Same sign as Optiland, term for term (§8.5.1), and now including the tilt
(§8.5.2), on Optiland's own model — a stop that carries **no clear aperture**:

| term (fringe) | on axis, Optiland | on axis, Taffeta | 20°, Optiland | 20°, Taffeta |
|---|---|---|---|---|
| 1 piston | −3.07025745 | −3.06931965 | −0.33372012 | −0.32918081 |
| 3 tilt | 0 | 0 | +0.13127773 | +0.13081716 |
| 4 defocus | −2.47474954 | −2.47380435 | +0.16869487 | +0.17371194 |
| 5 astigmatism | 0 | 0 | +4.15470765 | +4.15958479 |
| 8 coma | 0 | 0 | +0.08074603 | +0.08060711 |
| 9 spherical | +0.59307839 | +0.59308593 | +0.50071074 | +0.50181209 |
| 11 | 0 | 0 | −0.11645485 | −0.11635264 |
| 16 | −0.00263371 | −0.00263355 | −0.00188978 | −0.00127472 |
| 25 | −0.00021212 | −0.00021212 | −0.00019515 | −0.00020463 |
| 36 | −8.20699e-6 | −8.20700e-6 | −1.00695e-5 | −1.10566e-5 |

On axis: six non-zero coefficients, worst relative difference 3.8e-4, residual
7.3e-8 waves. At 20°: the seven coefficients of magnitude `≥ 5e-2` pinned — **the
tilt included** — worst `5.0e-3` waves absolute (Z4, 3.0e-2 relative, which the
pin takes as `2e-2` on `max(1, |want|)`), residual 5.9e-6 waves. Terms under the
`5e-2` floor agree to `5e-2` waves absolute; their *relative* differences run to
30 % (Z16, Z28), which is where the two models' fifth-order content differs, not
where the fit is.

The **RMS identity** holds to `1e-9` at both fields:
`rms(fit)² + rms(residual)² = Wavefront::rms_waves²`, because piston makes the
residual zero-mean and orthogonal to the fit. Synthetic wavefronts of known
terms come back to `1e-12` in both orderings, and a sample set that cannot
separate the basis (a fan) is an error rather than a garbage coefficient.

The wavefront's own RMS is pinned against Optiland's, both about the mean:
`1.483047` against `1.483616` on axis (2.4e-4 relative) and `1.836861` against
`1.834063` at 20° (1.5e-3), PV `4.952892` and `8.692147` waves. Optiland's
`OPD.rms()` is the *uncentred* RMS (`3.517260`, `1.856350`) and the oracle now
prints both, because the two differ by the piston and it is easy to pin the
wrong one.

### 8.4 The bench

`cargo test --release -p taffeta-seq --test seidel_zernike -- --ignored
--nocapture --test-threads=1`, 200 analyses per line, three clean runs:

```
cooke seidel: 0.001 ms/analysis
cooke seidel + opd(127 rays) + zernike-37: 0.326 / 0.332 / 0.334 ms/analysis (opd 0.241 / 0.246 / 0.244, fit 0.081 / 0.083 / 0.087)
cooke seidel + opd(721 rays) + zernike-37: 1.778 / 1.716 / 1.763 ms/analysis (opd 1.422 / 1.361 / 1.379, fit 0.352 / 0.349 / 0.369)
```

721 rays: **median 1.763 ms, range 1.716–1.778**; 127 rays: median 0.332,
range 0.326–0.334. Before this wave's perf work the same test read 2.089 ms and
0.379 ms (`opd 1.611 + fit 0.472`), so the whole pipeline is 1.19× faster and
the 37-term fit alone 1.34×.

**The ≤ 1 ms target at 721 rays is not met, and cannot be met inside
`taffeta-seq`.** Measured on the Cooke at 721 rays, one ray through seven
surfaces costs:

| piece | ms | share |
|---|---|---|
| `Surface::intersect` (taffeta-core) | 0.461 | 35 % |
| the interaction, `Refractive::interact` and friends (taffeta-core) | 0.604 | 46 % |
| per-surface index evaluation (`nk`) | 0.109 | 8 % |
| `records`, bookkeeping, `acos` of the incident angle | 0.135 | 10 % |

so 81 % of the trace is `taffeta-core`. `trace()` went 1.423 ms → 1.349 (one
outgoing-branch buffer for the ray, not one per surface) → 1.227 with `Indices`
hoisted out of the bundle loop, which is what `analysis/opd.rs` now calls. What
is left in this crate is the 0.135 ms of `records` bookkeeping; the next factor
needs `intersect`/`interact` about 1.8× faster in `taffeta-core` (C2's file), or
a second thread. At the 6-ring pupil (127 rays) the target is met with room:
0.33 ms.

### 8.5 Findings for the coordinator — and their fixes

The three findings below were all defects in `analysis/opd.rs`. This wave fixed
them (the file is now this task's), re-pinned every value they moved, and left
the ones they did not.

1. **The sign: `opd.rs` reported the negative of the standard wavefront.** It
   computed `OPL(ray) − n·t − (OPL(chief) − n·R)` where Optiland 0.6.3
   (`wavefront/strategy.py`) computes `opd_ref − opd` with
   `opd_ref = OPL(chief) − n·R` and `opd = OPL(ray) − n·t`. **Fixed**: the module
   computes `chief_to_reference − (OPL(ray) − n·t) − launch_offset`, and the
   three pinned assertions that compensated with `−want` are direct matches now
   (`the_zernike_fit_matches_optiland`, `the_noll_fit_is_the_same_surface_as_optiland`,
   and `a_real_optical_path_difference_has_w040_spherical_aberration`, whose `ρ⁴`
   coefficient is `+W₀₄₀`: `8.156e-2` against `8.144e-2` waves). The paraboloid,
   chief-ray and mirror tests in `tests/opd.rs` are sign-blind and were already
   right (`reference_radius_mm == 50.0` still holds).
2. **The off-axis tilt: the launch offset was measured along the wrong
   direction.** `Reference::sample` weighted `n·(origin − origin_chief)` by
   `self.direction`, the chief ray's *exit* direction, instead of the launch
   direction, leaving `n·(k_exit − k_launch)·Δorigin` in the OPD: a 396-wave
   linear term in `ρ_y` at 20°, which also buried every coefficient below `5e-2`
   waves in the fit. Optiland's `_restore_launch_phase` uses the **launch**
   direction cosines (`launch.L/M/N` against `reference.x/y/z`). **Fixed**, and
   the tilt now matches Optiland to 0.35 % (Fringe Z3 `0.130817` against
   `0.131278`, Noll 3 `0.065411` against `0.065641`) instead of being skipped.
   New test `an_aberration_free_off_axis_system_has_no_tilt`: a flat mirror
   folded 45° behind a dummy stop, at a 5° field — a system whose wavefront is a
   plane, so its OPD against the reference sphere is the sphere's even sag and
   its tilt is *exactly* zero. It reads `Z2 = −1.3e-12` and `Z3 = −6.9e-13`
   waves now, and `−7.7e3` waves with the old expression (checked by reverting it
   for one run).
3. **The silent 1e6 mm fallback: the reference sphere now comes from the stop
   index alone.** `Reference::build` took its radius from
   `ParaxialSystem::exit_pupil()`, which needs the stop's clear semi-diameter, so
   a bare stop silently fell back to a 1e6 mm sphere and flattened the
   wavefront. **Fixed** by adding `ParaxialSystem::exit_pupil_position()` (a
   named addition to `src/paraxial.rs`: the position from the stop index alone,
   with `exit_pupil()` reusing it) and taking the radius as the 3-D distance from
   the chief's image point to the exit pupil's place — Optiland's
   `exit_pupil_point_gcs` convention. Both ends are explicit rather than silent
   now: an infinite exit-pupil position (a telecentric image space, or an afocal
   system) makes the reference a *plane* through the image point
   (`reference_radius_mm = f64::INFINITY`, the honest value), and a system with
   no stop at all is `SeqError::NoStop`, because the pupil is then genuinely
   undefined. The no-clear-aperture model now works: before, it read `rms
   1.485089` on axis and `1.857864` at 20° (0.1–1.3 % off Optiland); now
   `1.483047` and `1.836861`. New test
   `a_system_without_a_stop_has_no_wavefront_reference` pins the error, and the
   whole Zernike pin above runs on `tutorial(None)`.

### 8.6 Perf work in the OPD path

Three changes, all verified against the values above:

1. **`tests/seidel_zernike.rs`'s fit is column-major.** `ZernikeFit::fit_samples`
   builds the design matrix once, by columns, so `AᵀA` is 703 contiguous dot
   products (`dot`, four accumulators) instead of an accumulate-by-sample loop
   over a 37-wide row, and the fitted surface is an AXPY over the same columns
   rather than a second Zernike pass. The reordering moves the coefficients by at
   most `2.0e-15` waves (measured by reversing the sample order), far inside
   `1e-12`. Fit: 0.472 → 0.352 ms at 721 rays.
2. **`src/trace.rs`: one outgoing-branch buffer per ray** instead of one per
   surface (`Vec::with_capacity(2)` × 5047 per wavefront), and **`Indices`** —
   every medium's index at the trace wavelength, evaluated once per bundle —
   with `trace_with`. `trace()` keeps its signature and now delegates. The OPD
   path calls `trace_with`; the trace is 1.423 → 1.227 ms.
3. Nothing in `analysis/opd.rs` allocates per sample beyond the sample itself,
   and the reference sphere's geometry is four dot products.

### 8.7 Tests and counts

155 tests in `crates/taffeta-seq` (was 152), 769 in the workspace. The three new
ones are `the_cooke_opd_rms_matches_optiland`,
`an_aberration_free_off_axis_system_has_no_tilt` and
`a_system_without_a_stop_has_no_wavefront_reference`; the earlier eight of this
section are unchanged in intent and re-pinned in value. `tests/seidel_zernike.rs`
is 756 → 908 lines.

`cargo test --workspace` green (769 passed, 0 failed), `cargo clippy --workspace
--all-targets` 0 warnings, `cargo doc -p taffeta-seq --no-deps` 0 warnings.

Files this wave touched, for the coordinator: `src/analysis/opd.rs` (the three
fixes), `tests/seidel_zernike.rs` (re-pins and the three tests),
`docs/optiland_seidel_zernike_oracle.py` (an `rms about the mean` line, the
convention `Wavefront::rms_waves` uses), plus two files outside that set, both
named here as agreed: `src/paraxial.rs` (`exit_pupil_position()`, which the task
asked for) and `src/trace.rs` (`Indices` + `trace_with` and the buffer hoist,
§8.6). No file of C3's was touched, and nothing was committed.
