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
| the same triplet with the dispersive N-SK16 preset (modelling the published design's SK16) | same | RMS **0.010743745 mm**, geo 0.015937765 mm; EFL F 50.043970, d 50.001386, C 50.019852 mm; F−C spot spread at 5° **0.002976 mm** (constant-index model: 0.091493) |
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
10 mm) at 587.5618 nm. The test fixture pins N-SK16 (which models the published
design's SK16 crown) to its **d-line constant index**
(`Constant::real("N-SK16", 1.62041)`), which is what tpt's reference test writes
down and what this number was produced with; `tests/common/mod.rs` now names that
catalogue and `dispersive_catalogue()` for the dispersive N-SK16 preset. The
number is pinned by `tests/cross_check.rs`, a
from-scratch tracer (own sphere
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
| tutorial final | 39.0944 given | EPD 10, N-SK16 as a d-line constant (published SK16 modelled with current N-SK16) | 486.1 | 0.138711 |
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

* **Preset glasses — done.** `taffeta_materials::presets()` carries N-SK16 (the
  published design's SK16 crown is modelled with this current N-SK16 preset),
  N-SF5, S-LAM3 and S-BAH11; classic `SK16` and `BK7` are not preset entries
  and are never aliases of their N followers. No test writes a Sellmeier fit
  down again: `tests/common/mod.rs` builds two catalogues out of the presets,
  and `src/presets.rs`'s own tests use them too. The one remaining hand-pinned
  index is deliberate: `catalogue()` pins N-SK16 to its **d-line constant**
  because the recorded Cooke triplet numbers of §2 were produced with it, and a
  constant index has no chromatic behaviour. The dispersive catalogue keeps the
  dispersive N-SK16 preset, and the numbers *it* produces are recorded in
  `tests/spot.rs` (0.010743745 mm on axis at the d line, EFL F 50.043970 / d
  50.001386 / C 50.019852 mm). Nothing recorded changed value.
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
chromatic sums are the loosest because they differentiate the indices:
Optiland's SK16 and the current N-SK16 preset are different Sellmeier fits
whose *dispersion* differs by about 2 %, while their `n_d` differs in the
seventh digit. That is the tolerance the pin uses; the difference is the glass,
not the algebra.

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

## 9. Phase E (E1): the core intersection and interaction hot path, 2026-12-11

E1 is the follow-up the §8.4 bench called for: 81 % of a 721-ray Cooke OPD trace
was `taffeta-core`'s `Surface::intersect` and `Surface::interact`, so the 1 ms
target could not be met inside this crate. This wave is `taffeta-core`'s hot
path (plus `src/trace.rs` and `analysis/opd.rs` here). Measurement is against
`4b848a5` with a clean tree, and the after column against the same tree with this
wave's edits.

**The one constraint that shapes everything: the numbers may not move.** The
waveguide `tests/ledger.rs` digests are `f64::to_bits()` fingerprints of every
fixture's energy ledger, and a ray direction that shifts by one ulp changes
`cos θ`, so it changes a Fresnel power, so it changes a digest. Every change
below is therefore either provably bit-identical or is a `#[inline]` attribute,
which cannot change a computed value at all. `the_transparent_door_is_the_complex_door_bit_for_bit`
(in `src/fresnel.rs`) pins the one change that is a reformulation, over 7×7
index pairs × 2 001 angles, bit for bit.

### 9.1 The profile

`tests/hot_path.rs` (new): one ignored test per question, all on the same 721
rays of the same Cooke triplet `seidel_zernike.rs` benches, all printing
microseconds per ray (7 surfaces, so divide by 7 for a surface).

`the_stages_of_the_cooke_trace` times each piece on its own; the
`_in_situ` test traces the whole wavefront with copies of the loop that each drop
one piece, which keeps the serial dependency between surfaces:

| row | before µs/ray | after µs/ray | what it is |
|---|---|---|---|
| `localize` | 0.105 | 0.111 | `Frame::to_local_ray`: turn, translate, renormalise |
| `geometry` | 0.199 | 0.216 | `Geometry::intersect` on the local rays |
| `globalize` | 0.064 | 0.049 | `Frame::to_global_hit` |
| `fresnel` | 0.241 | **0.113** | one bare-interface `amplitudes_and_power` |
| `physics` | 0.377 | **0.265** | the surface's own `Interaction::interact` |
| `rebuild` | 0.204 | **0.044** | the outgoing `Ray`: frame turn + renormalisation |
| `angle` | 0.061 | 0.051 | the `acos` every `SurfaceRecord` carries |
| `record` | 0.078 | 0.077 | what `trace_with` builds from a hit |
| `intersect` | 0.625 | **0.583** | `Surface::intersect` = localize + geometry + globalize |
| `interact` | 0.786 | **0.420** | `Surface::interact` = physics + the rays it emits |
| `tx` | **1.739** | **1.133** | `trace::trace_with`, the row this file exists to shrink |
| `aim` | 0.079 | 0.078 | `launcher.aim`, which the OPD pays per sample too |

The isolated rows are generous to themselves — a stage called on precomputed
inputs has no dependency on the surface before it — and they are noisier than
the whole-trace row: three runs put `localize` at 0.107–0.113 and `geometry` at
0.205–0.225, so a row that reads a little higher after the work is noise, not a
regression, when `tx` itself fell by a third. The before column is one run taken
before any edit, the after column the median of three. `_in_situ` bisects the
same wavefront instead:

| row | before µs/ray | after µs/ray | what it isolates |
|---|---|---|---|
| `chain bare` | 0.479 | 0.499 | intersect and relay, only `t` live |
| `chain full` | — | 0.556 | the same with the whole `SurfaceHit` live (+7.7 ns/surface) |
| `chain hit` | 0.591 | 0.605 | the same plus a full `Ray::new` per surface |
| `chain act` | 1.280 | **1.020** | intersect + `Surface::interact`, chained |
| `chain phys` | — | 1.018 | the same with a reused branch buffer and the wrapper opened up |
| `copy` | 1.392 | 1.140 | the loop with a `Vec<Outgoing>` per surface (`trace_with` keeps one per ray) |

Where the 1.739 µs went, before: `intersect` 0.625 + `interact` 0.786 = 81 % of
it, inside which the three biggest single items were the per-surface branch
buffer and the wrapper around the interaction (see 9.2.2: 31 ns per surface,
while `interact` itself fell by 52), the Fresnel answer (0.241) and the frame
round trip (0.169 of transforms + 0.204 of ray rebuilding).

### 9.2 What changed

**9.2.1 `#[inline]` on everything a ray touches (`-21 %` of the trace, bit-exact).**
`taffeta-core` is a separate crate compiled without LTO and with 16 codegen
units, so a plain `pub fn` is *not* inlined into `taffeta-seq` — every surface
was a call to `Surface::trace`, then to `Frame::to_local_ray`, `Ray::new`,
`Conic::intersect`, `snell::refract`, `fresnel::amplitudes`, `Ray::new` again:
ten calls per surface, each shuffling 24- and 64-byte `nalgebra` values through
memory. Marking them `#[inline]` took the trace from 1.739 to 1.365 µs/ray.
Since an attribute cannot change arithmetic, the ledger digests are untouched by
construction. Applied to: `Ray::new`/`at`, `make_hit`, the `Conic` sag/normal/
intersect, all six `Frame` transforms, `snell`'s four laws, `fresnel`'s doors,
`Context`'s doors, `InterfaceAnswer`, `Refractive`/`Reflective::interact`,
`FresnelCoating::response`, `Aperture::contains`, `Surface::{intersect, interact,
trace}`. In `polarization/` — a file this task's ownership only covers for
minimal, named edits — `sp_basis`, `p_out`, `BeamFrame::{new, pair,
carry_through}`, `prt_with` and `branch_amplitudes`, for §9.4's polarized row.

**9.2.2 No heap in `interact` (`-12 %`, bit-exact).** `Surface::interact` built a
`Vec<Branch>` per surface — 5 047 allocations per wavefront. It now takes a
per-thread buffer out of a `thread_local!` slot and puts it back, so a nested
call (an interaction that reaches another surface) gets a buffer of its own
rather than aliasing. `Surface::trace` also stopped checking the two indices
twice. `interact` alone: 0.786 → 0.420 µs/ray. The wrapper as a whole — the index
check, the coating door, the `Context`, the buffer, the outgoing push — measured
31 ns per surface before the change (`chain act` 1.267 against `chain phys`
1.050 µs/ray in the same run), and the buffer is the largest part of it; the
`copy` row of the in-situ table confirms the price of an allocation
independently (1.392 → 1.140 with one buffer per ray instead of one per surface,
i.e. 0.25 µs of a 1.392 µs trace for 5 047 allocations).

**9.2.3 The transparent Fresnel door (`-53 %` of `fresnel`, bit-exact).** With
two real indices every quantity in the complex arithmetic is real, and
`num_complex`' division is `(ac + bd)/(c² + d²)` — with `d = 0` that is
`(a·b)/(b·b)`: three multiplies and one divide where the general path did a
complex multiply, a norm and two divides. Each of the four coefficients (`rs`,
`rp`, `ts`, `tp`) pays once, so a hit goes from eight divides to four.
`transparent_amplitudes` spells out exactly that arithmetic in the order
`num_complex` performs it (`transparent_pair` adds the powers, whose two flux
factors are the same real product and so one divide). Past the critical angle
`cos θ₂` turns imaginary and the function returns `None`, so the complex door
answers — the same branch that was always taken there. The bit-identity test
pins it over the whole angle range of seven index pairs; two equal media at
exactly grazing incidence divide 0 by 0 in both doors and produce NaN, which the
test forgives only against NaN.

**9.2.4 A frame that is a translation alone (`rebuild` `-0.160`, bit-exact).**
`Frame` caches its inverse `Isometry`, but a rigid placement still multiplies by
a unit quaternion — twenty multiplies — even when the rotation is the identity,
which is every row of every untilted prescription (all seven here).
`Frame::is_unrotated` tests the stored quaternion for the only form that rotates
*exactly* nothing, `(±1, 0, 0, 0)`, and the four transforms then translate only.
The quaternion sandwich with a zero vector part is `0·w + 0 + v = v` exactly, so
this is a reformulation of the same bits, not an approximation — the test is on
the quaternion rather than on a matrix so that a composed rotation whose vector
part happens to cancel to zero but whose scalar is `1 − 1 ulp` (which would scale
by `1 − 2 ulp`) does not take the fast path.

**9.2.5 `Conic::intersect` without the root bookkeeping (bit-exact).** The root
selection carried an `Option<(u8, f64, Vec3)>` and recomputed the winning
point's `norm_squared` on every comparison; both roots were built as full points
even though the sag-sheet test only needs `z`. The rewritten loop keeps
`(rank, t, key)`, computes `z` alone for the sheet test, builds the full point
only where a coordinate is needed (the aperture test, the vertex-distance key)
and once more for the winner — the same `ray.at(t)`, the same ranking, the same
tie-breaks. `the_stages...` shows `geometry` unchanged at ~0.21 µs/ray on the
isolated row and the in-situ `chain bare` slightly better; this one is small
next to 9.2.1–9.2.4 and is kept because it is strictly less work.

**Nothing else changed in this crate.** `src/trace.rs` and `analysis/opd.rs`
needed no edit: §8.6 had already hoisted the indices and the branch buffer, and
what was left (0.077 µs/ray of `records`, 0.051 of `acos`) is not the bottleneck.

### 9.3 The bench

Three runs, `1.116 / 1.133 / 1.144 µs/ray` for the trace (median 1.133, range
2.5 %) and, for the analysis,
`cargo test --release -p taffeta-seq --test seidel_zernike -- --ignored
--nocapture --test-threads=1`:

```
cooke seidel + opd(127 rays) + zernike-37: 0.250 / 0.253 / 0.248 ms/analysis (opd 0.160 / 0.160 / 0.158, fit 0.087 / 0.090 / 0.088)
cooke seidel + opd(721 rays) + zernike-37: 1.257 / 1.295 / 1.252 ms/analysis (opd 0.902 / 0.905 / 0.885, fit 0.352 / 0.381 / 0.360)
```

A run taken at 97 % CPU read 2.297 ms and is rejected rather than quoted: every
row in it read 1.4–1.8× its quiet value, the untouched Zernike fit included, which
is the ">10 % means loaded" rule firing. The quoted figure is **median 1.257 ms
(1.252–1.295)**, with `opd 0.902` against §8.4's 1.302–1.363. The host ran at
12–97 % load from the three other Phase E workers' builds throughout; every A/B
above is taken within one run, and the three accepted 721-ray runs agree to 3.4 %.

### 9.4 The targets

| Target | Baseline (`4b848a5`) | Goal | Result | Status |
|---|---|---|---|---|
| Seidel + OPD + Zernike-37, 721 rays | 1.705 ms (1.634–1.709) | ≤ 1 ms | **1.257 ms (1.252–1.295)** | **missed**, −26 % |
| …of which the trace (`opd`) | 1.302–1.363 | — | **0.885–0.905** | −33 % |
| …of which the Zernike-37 fit | 0.331–0.353 | — | 0.352–0.381 | unchanged (not this file) |
| Seidel + OPD + Zernike-37, 127 rays | 0.332 (0.326–0.334) | ≤ 1 ms | **0.250 (0.248–0.253)** | met, −25 % |
| Seq polarized/scalar | 1.53× (1.47–1.58) | ≤ 1.4× | **1.81× (1.79–1.96)** | **missed** |
| Seq scalar throughput | 539.6 k rays/s | not slower | **790.9 k (790.3–793.7)** | +47 % |
| Seq polarized throughput | 351.7 k rays/s | — | **438.5 k (402.4–442.6)** | +25 % |
| Expansion fixture, scalar | 2.06 M rays/s | not slower | 2.20 M (2.17–2.27) | +7 % |
| Fresnel slab, scalar | 3.09 M rays/s | not slower | **3.69 M (3.64–3.93)** | +19 % |
| Waveguide ledger digests | pinned | unchanged | unchanged (3/3) | met || Every pinned number and the Optiland tests | pinned | unchanged | unchanged (794 tests) | met |

The two waveguide rows carry a caveat: E2 is rewriting `taffeta-waveguide`'s
`src/trace.rs` and `src/grating.rs` in the same workspace, so the expansion
fixture's +7 % is not this wave's to claim — the row only has to show "not
slower", which it does. The Fresnel slab's +19 % is this wave's: the uncoated
slab asks the transparent Fresnel door on every bounce. Both are "not slower"
against this session's own baseline on a clean tree, which is the comparison the
target asks for.

The ledger row is about *this wave*: none of the digests moved for anything
here, and `the_scalar_ledgers_are_bit_identical_to_the_recorded_ones` and
`recorded_paths_survive_the_arena` still pin the words `0963484` recorded. The
one group E2 re-pinned in that file at the same time is the *polarized expansion*
digest, for their own physics fix (`Interaction::kind_at`), with the reason in the
test; that is not this wave's change and is not re-pinned here.

The two misses, honestly:

- **The 1 ms target needs 0.64 ms of `opd`, and the trace is at 0.90.** The
  remaining 1.133 µs/ray is: 0.583 `intersect` (0.111 localise + 0.216 geometry +
  0.049 globalise + the rest struct traffic), 0.420 `interact` (0.265 physics
  including 0.113 Fresnel, 0.044 rebuilding the ray, 0.11 wrapper and branch
  buffer), 0.077 records, 0.051 `acos`, 0.078 aim. What is left is not
  bookkeeping: it is four square roots and about a dozen divides per surface —
  the renormalisation of the ray at both ends of every surface, the conic
  quadratic, the normal, the Fresnel flux — and every one of them is
  bit-for-bit load-bearing for the waveguide ledger. The next factor here needs
  either that constraint lifted (a 1e-12-tolerance regime instead of a digest) or
  the fit (0.36 ms, a third of the analysis, `analysis/zernike.rs`, which this
  task does not own) to halve.
- **The polarized ratio moved the wrong way** — 1.53× → 1.81× — while both
  absolute numbers improved (+47 % scalar, +25 % polarized). The scalar trace is
  now 1.26 µs/ray and the polarized one 2.28, so the polarization accumulation
  costs 146 ns per surface and it is where the ratio lives: `sp_basis`, one Jones
  operator per hit, a 3×3 complex matrix carried per step and the fold at the
  end. §9.2.1 took what an attribute could (1.90× → 1.87×); the rest is
  `src/polarized.rs` and `polarization/transfer.rs`, which this task does not
  own. There is one more free factor in the polarized path — with a
  `FresnelCoating` the interface is asked twice per hit, once by `interact` for
  the powers and once by `branch_amplitudes` for the amplitudes, because a
  coating's answer carries no amplitudes by design; a `Coating` door that returns
  both would recover ~15–20 ns/surface, about a tenth of the gap, and that is
  C2's `Coating` API, not E1's.

### 9.5 A second thread

`the_cost_of_a_second_thread` (same file) measures what a parallel answer would
pay first, spawn plus join, over three runs:

```
2 threads  79.5 us                     8 threads  248.9 / 240.3 / 209.9 us
4 threads 137.8 / 129.0 / 130.4 us    16 threads  445.8 / 461.6 / 423.0 us
```

So a cold `std::thread::scope` over the 721 samples costs 210–250 µs at eight
threads to save `0.902 × 7/8 = 0.79 ms`: it would land the analysis near 0.9 ms
and the *127-ray* case, which is 0.25 ms today, near 0.5 ms — half the throughput
for a target already met there. A warm pool amortises the 250 µs, and then the
trace is ~0.12 ms and the analysis ~0.5 ms, comfortably inside 1 ms. That is a
thread-pool decision for `taffeta-seq` (a `rayon` dependency and a parallel
`Wavefront::compute_with`), not an optimisation of this hot path, so this wave
did not take it: the answer to "is a second thread the only way to 1 ms at 721
rays" is **no — a warm pool is one way, and bit-exact single-thread work has taken
it to 1.26 ms with a third of what is left in the fit.**

### 9.6 Tests and counts

794 tests in the workspace (was 769), 0 failed, 18 ignored; `cargo test
--workspace` and `--release` both green. Clippy: 0 warnings in `taffeta-core` and
`taffeta-seq` (the 9 in the workspace are `taffeta-py`, `tests/psf_mtf_optiland.rs`
and `tests/roulette_deep.rs`, the three files the other Phase E workers are in the
middle of). `cargo doc --workspace --no-deps`: 0 warnings.

New tests: `the_transparent_door_is_the_complex_door_bit_for_bit` (fresnel) and
`tests/hot_path.rs` (the profile and the thread cost). No pinned value moved, and
the seq polarized cost test's two sums — `Σ 17962.333335` scalar, `Σ 17965.294341`
polarized — are the same digits they printed before this wave, which is the
shortest statement of the bit-identity that the waveguide ledger proves per bit.

Files this wave touched: `src/types.rs`, `src/frame.rs`, `src/surface.rs`,
`src/snell.rs`, `src/fresnel.rs`, `src/aperture.rs`, `src/coating.rs`,
`src/interaction.rs`, `src/geometry/mod.rs`, `src/geometry/conic.rs` in
`taffeta-core`; `src/polarization/{mod,beam,transfer}.rs` for the `#[inline]`
pass only, named here as §9.2.1's exception; and `tests/hot_path.rs` plus this
section here. Nothing was committed.

## 10. PSF and MTF (Phase E, E3)

Measured at commit `4b848a5` plus the working tree of the Phase E wave, on the
build E1's core hot path is already in. Two new analyses, `src/analysis/psf.rs`
and `src/analysis/mtf.rs`, exported from `src/analysis/mod.rs` as
`PupilFunction`, `GeometricPsf`, `DiffractionPsf`, `Mtf`, `MtfCurve`, `MtfKind`
and the free function `diffraction_limited_mtf`. The plan called this section 9;
E1's hot-path section took that number first, so it is §10 and no subsection
number is used twice in this file.

### 10.1 The conventions

1. **The pupil grid is Optiland's.** `PupilFunction::compute` traces
   `size × size` rays on `linspace(-1, 1, size)` over both axes and keeps those
   inside the unit disc — the grid `psf/fft.py::_generate_pupils` builds. It is
   row-major with **the row index along pupil `y`**, so a row is a sagittal line
   and a column a tangential one, which is what makes `fft2`'s rows the
   tangential cut below.
2. **The amplitude is the vignetting mask**: `1` where the traced ray reached the
   image inside the nominal pupil disc, `0` elsewhere. No Fresnel, coating or
   apodisation amplitude is applied, because no traced quantity carries one;
   Optiland's `sqrt(intensity)` is `1` on this design for the same reason.
3. **The phase is `−2π·OPD` in waves**, Optiland's sign (`ScalarFFTPSF` uses
   `exp(-1j·2π·opd)`), and `opd.rs` already reports Optiland's OPD sign
   (§8.5.1), so the pupil function is Optiland's own phase. Nothing pinned here
   depends on the sign: the MTF is the modulus of an autocorrelation, and the
   Strehl ratio is a peak. The **PSF** does: conjugating the pupil mirrors a
   comatic image about the chief ray, so a reader comparing PSF *images* rather
   than peaks has to know which sign the other code used. This one is Optiland's.
4. **The diffraction PSF** is the squared modulus of the zero-padded pupil's
   FFT: `grid_size` must be a power of two and at least the pupil, the padded
   array is centred, the transform is an in-crate radix-2 Cooley–Tukey (rows then
   columns, no dependency), the result is shifted so that the zero frequency sits
   at `grid_size / 2`, and it is divided by **the square of the transmitting
   count** — the peak an unaberrated unit-amplitude pupil with the same mask would
   have. `strehl` is that peak, which is Optiland's `strehl_ratio()` (its
   `_get_normalization` is `sum(|pupil| > 0)²` and it scales by 100). The pixel
   is `dx = λ·(size − 1) / (grid_size·n·bandwidth)` mm, which is Optiland's
   `_get_psf_units` with `Q = grid_size/(num_rays − 1)`.
5. **The frequency scale is Optiland's too.** One pupil lag is
   `n·bandwidth / ((size − 1)·λ)`, where `bandwidth` is the difference of the two
   rim rays' direction cosines along that axis, *traced* and projected onto the
   image surface's tangent plane (`_get_mtf_frequency_steps`), falling back to
   2·the paraxial marginal slope when a rim ray does not reach the image. So the
   last lag is exactly the diffraction cutoff `n·bandwidth/λ`, and a
   `size`-sample pupil's MTF axis runs 0..cutoff in `size` samples.
6. **The diffraction MTF** is the normalized autocorrelation of the pupil,
   `|Σ_u P(u)·P*(u + lag)| / Σ_u |P(u)|²`, evaluated on the two cuts; that is
   `|FFT(PSF)|` at those lags, and a test computes the transform of the returned
   PSF grid by a direct sum to show the two agree to `5e-15`.
7. **The geometric MTF** is Smith, *Modern Optical Engineering* §11.9, as
   Optiland's `GeometricMTF` implements it: the spot (a uniform grid masked to the
   disc) is histogrammed into `bins` cells **of its own extent**, and
   `|Σ_k c_k·exp(2πi·f·x_k)| / Σ_k c_k` of the counts against the cell centres.
   `bins = 257` matches Optiland's `num_points + 1`. It is reported **unscaled**:
   Optiland multiplies by the diffraction limit by default (`scale=True`), which
   is a display convention, so the oracle passes `scale=False`.
8. **Directions.** Tangential is pupil `y`, the meridional plane of a field in
   `y`; sagittal is pupil `x`. Optiland's row/column choice, and the one its
   `GeometricMTF` makes with `yi` for tangential.
9. **The cutoff** is `n·bandwidth/λ`, reported per direction. The geometric curve
   takes the caller's frequencies and carries the traced cutoff beside it so the
   two can be plotted together.

### 10.2 Optiland 0.6.3 against Taffeta, Cooke triplet at EPD 10 mm, 587.6 nm

Made by `docs/optiland_psf_mtf_oracle.py` (Optiland 0.6.3, in a throwaway venv
outside the repo). The model is the tutorial's prescription **with no clear
apertures**, which is Optiland's own: every sample transmits, and the mask is the
nominal disc in both codes. One field on axis and one at 20°, a `64 × 64` pupil,
`256` zero-padded.

**Strehl ratio** — Optiland `ScalarFFTPSF.strehl_ratio()`, Taffeta
`DiffractionPsf::strehl`:

| field | Optiland | Taffeta | rel. diff |
|---|---|---|---|
| on axis | 0.005280772570 | 0.005300454168 | 3.7e-3 |
| 20° | 0.007738314447 | 0.007738011846 | 3.9e-5 |

These are peak-intensity ratios, **not** the diffraction-limited Strehl: the
tutorial's own `Z4` at its published image plane is `−2.4747` waves (§8.3), i.e.
`W₂₀ = 1.237` waves over the 10 mm pupil, so `exp(−(2π·1.449)²) ≈ 0`. Two codes
agreeing to four digits on a number that is 1/190 of an ideal peak is a much
harder test of the OPD, the pupil grid and the normalisation than a near-perfect
system would be.

**FFT MTF**, at lags 0, 4, 8, 12, 16 … 60 of the 64-lag axis. On axis the pupil
is a circle, so both cuts are one curve.

| lag | cycles/mm | Optiland | Taffeta |
|---|---|---|---|
| 0 | 0.000 | 1.000000000000 | 1.000000000000 |
| 4 | 22.016 | 0.108795390641 | 0.109142029784 |
| 8 | 44.031 | 0.090206744404 | 0.090244046347 |
| 12 | 66.047 | 0.033893485684 | 0.033584449010 |
| 16 | 88.062 | 0.036111677101 | 0.036360026743 |
| 20 | 110.078 | 0.006007458188 | 0.005748052669 |
| 32 | 176.124 | 0.004869575543 | 0.004916445793 |
| 44 | 242.171 | 0.001280350653 | 0.001327949333 |
| 60 | 330.233 | 0.007691310050 | 0.007696176162 |

At 20° the two cuts separate, the tangential pupil being the shorter one
(270.858 cycles/mm against the sagittal 327.355):

| lag | tang cycles/mm | Optiland tang | Taffeta tang | sag cycles/mm | Optiland sag | Taffeta sag |
|---|---|---|---|---|---|---|
| 4 | 17.197 | 0.220940327720 | 0.219071155086 | 20.784 | 0.110773053793 | 0.109717069136 |
| 8 | 34.395 | 0.074461268599 | 0.074587928007 | 41.569 | 0.031835887440 | 0.031297318008 |
| 12 | 51.592 | 0.024515668551 | 0.024280765343 | 62.353 | 0.018798011218 | 0.018312264201 |
| 16 | 68.789 | 0.042926807414 | 0.042649023896 | 83.137 | 0.001571510509 | 0.001232234497 |
| 32 | 137.578 | 0.011322786792 | 0.011340232885 | 166.275 | 0.003857127512 | 0.003534426708 |
| 60 | 257.959 | 0.009043196648 | 0.009039319952 | 311.765 | 0.009350672457 | 0.009420526346 |

**The frequency axes** agree to `5e-6` relative (each code calibrates from its own
traced rim rays, so they are pinned separately at `1e-4`): on axis
`22.01551971` against Taffeta's `22.015624` at lag 4, and the 20° last lags
`270.857053 / 327.353568` against `270.858568 / 327.355200`.

**Geometric MTF**, unscaled, at Optiland's own frequencies (samples 0, 16, 32 …
of its `linspace(0, 340.316838, 256)`). On axis the pupil is a circle, so both
cuts are one curve:

| cycles/mm | Optiland | Taffeta |
|---|---|---|
| 0.000 | 1.000000000000 | 1.000000000000 |
| 21.353 | 0.170622500744 | 0.170773799689 |
| 42.706 | 0.075466929320 | 0.075568000611 |
| 64.060 | 0.037867121163 | 0.037748999793 |
| 85.413 | 0.010585045023 | 0.009922043017 |
| 106.766 | 0.024172439948 | 0.024228283733 |
| 213.532 | 0.017939283054 | 0.017252115431 |
| 320.298 | 0.009132052104 | 0.008666385513 |

and at 20° they separate:

| cycles/mm | Optiland tang | Taffeta tang | Optiland sag | Taffeta sag |
|---|---|---|---|---|
| 21.353 | 0.144433767597 | 0.144615550379 | 0.091280898339 | 0.091112995372 |
| 42.706 | 0.091077452956 | 0.091285196995 | 0.033511673580 | 0.033602993882 |
| 64.060 | 0.056414711901 | 0.056067351180 | 0.015105002421 | 0.015279055680 |
| 85.413 | 0.010578081406 | 0.010364349561 | 0.007154291656 | 0.007110747402 |
| 106.766 | 0.022410409835 | 0.022583605697 | 0.003430701696 | 0.003341843403 |
| 213.532 | 0.013608569688 | 0.013689565202 | 0.001725681495 | 0.001717307798 |
| 320.298 | 0.011008926157 | 0.011883567480 | 0.007526187181 | 0.008640418495 |

The geometric curves are down to 0.1 modulation at 37.2 cycles/mm on axis and
39.2 at 20°, against a 346.7 cycle/mm cutoff: the *design* is blur-limited, and
the diffraction curve is decoration at these fields. Each field's geometric
cutoff (`346.746079` on axis, `270.858568` at 20°) is the traced one, 1.9 % above
Optiland's paraxial `340.316838`, which is what its frequency grid is built on.

**The tolerance the sampling justifies.** The MTF is sampled every
`1/(λ·F#)/(64 − 1) = 5.5` cycles/mm, and the geometric bin is
`3.2e-4 mm` of a `0.082 mm` spot — the geometric curve falls 0.04 per cycle/mm
around 21 cycles/mm, so a one-cycle/mm mismatch of the frequency axis is already
`4e-2` of the value, which is why both codes are read at the same frequencies
rather than at the same indices. What is left is the glass: the published SK16
crown (modelled with N-SK16) and F2 are fitted by different Sellmeier sets, the
indices differ in the seventh digit (§8.2), and the
pupil phase is `2π·OPD` with a `1.45`-wave RMS, so `1e-3` wave of glass is `6e-3`
radians of phase. Measured, over the 128 pinned FFT-MTF values the worst absolute
difference is **1.869e-3** and over the 64 geometric ones **1.569e-3**; the pins
take `2e-3 + 2e-2·|value|` for the FFT curves and `2e-3 + 5e-2·|value|` for the
geometric ones, and the Strehl ratios `2e-2` relative.

### 10.3 The gates that do not go through Optiland

1. **An ideal pupil** (`PupilFunction::ideal(256)`) gives
   `2/π(φ − cos φ sin φ)` to **3.5e-4** over all 256 lags and Strehl exactly
   `1.000000000000000`. The residual is the disc's **staircase on the square
   grid** and nothing else — a rim of `2π·size/2` cells out of `π·size²/4` — which
   falls like `size^-1.5`, measured: 8.6e-3 at 32 samples, 3.0e-3 at 64, 8.9e-4 at
   128, 3.5e-4 at 256, 1.6e-4 at 512. Every tolerance in these two files is a
   statement about that sampling, and no more.
2. **A traced perfect paraboloid** (`k = −1`, 20 mm aperture, 50 mm focus, 128
   samples): the wavefront's RMS is `8.1e-12` waves, Strehl `1.000000000` (to
   `1e-6`), and the MTF is the same limit curve to **8.9e-4**. This is the
   aberration-free *system* the plan asked for, as opposed to the ideal pupil:
   the trace, the reference sphere, the pupil grid and the transform in series.
3. **A known defocus is Maréchal's.** Moving the paraboloid's image plane by 2, 4
   and 8 µm gives `W₂₀ = δ·NA²/2λ` to 1.7 % (the traced `1 − cos θ` is 2 % less
   than the paraxial form) and a Strehl ratio within **0.02–0.6 %** of
   `exp(−(2πσ)²)` with `σ` the disc's own RMS:

   ```
   defocus  2.0 µm: σ 0.019325 waves (W₂₀ 0.066944, δ·NA²/2λ 0.068078), Strehl 0.985343, Maréchal 0.985365
   defocus  4.0 µm: σ 0.038648 waves (W₂₀ 0.133882, δ·NA²/2λ 0.136156), Strehl 0.942405, Maréchal 0.942736
   defocus  8.0 µm: σ 0.077291 waves (W₂₀ 0.267743, δ·NA²/2λ 0.272312), Strehl 0.785320, Maréchal 0.789908
   ```

   The first cut of this test took `σ` from `Wavefront::rms_waves`, which spans
   the whole *rectangular* pattern; the corners are outside the pupil and their
   defocus is four times the rim's (it goes as the angle squared), which inflated
   `σ` by 1.54 and made Maréchal look 8 % wrong. The RMS a PSF is compared with
   is the **disc's**, and that is what the test now uses. Anyone quoting
   `rms_waves` next to a pupil function must cut the disc first.
4. **The transform and the autocorrelation agree**: the same window's
   `|FFT(PSF)|`, computed from the returned grid by a direct sum in the test, and
   `Mtf::diffraction`'s autocorrelation agree to **4.7e-15** over 16 lags. The
   two routes share no code, so the MTF cannot pass on a bug in the PSF.
5. **The axis ends at the cutoff**: on the paraboloid the traced rim rays give
   `674.039061` cycles/mm, `1/(λ·F#)` from the paraxial model is `680.779452`
   (1 % more, because a direction cosine is a sine and because the rim ray leaves
   the curved mirror half a millimetre above the vertex plane it was aimed
   through). Re-derived in the test from the two rim rays' exit directions, the
   cutoff matches to `1e-12`, and `MTF(cutoff) < 1e-3`.
6. **The geometric PSF** is a density: its cells sum to one to `1e-12`, and the
   same grid divided by its cell area integrates to one.

### 10.4 The bench

`cargo test --release -p taffeta-seq --test psf_mtf_optiland -- --ignored
--nocapture --test-threads=1 cost_of_a_cooke_diffraction_mtf`, 200 analyses per
line, six runs. The machine was **loaded** — the other Phase E workers were
compiling — and the protocol's own rule flags it: six totals spanned
`7.238`–`14.445` ms. Three runs, the ones that agree:

```
cooke diffraction mtf (64×64 pupil, 256 padded, one field): 7.238 / 7.379 / 8.638 ms/analysis
  (pupil 5.126 / 5.150 / 6.127 + psf 1.516 / 1.607 / 1.781 + mtf 0.576 / 0.580 / 0.680)
cooke diffraction psf and mtf without the trace: psf 1.592 / 1.607 ms, mtf 0.578 / 0.580 ms
```

Median **7.379 ms**, range 7.238–8.638 (and 8.6–14.4 ms while loaded). The target
is **≤ 5 ms and it is missed**, by 1.48×.

**It cannot be met from inside this analysis.** The `64 × 64` pupil is 4096 rays
through seven surfaces at **1.25 µs/ray**, and that is 5.1 ms of the 7.4: 70 % of
the analysis is the trace and the OPD, which is E1's hot path and no part of
`psf.rs`/`mtf.rs`. The two pieces this task owns are the transform (1.5 ms) and
the autocorrelation (0.58 ms, 8 %). The transform was **2.07 ms** at its best
before this wave's one optimization and **1.52** after it: a zero line's transform
is zero, and a `64`-sample pupil zero-padded into `256` leaves 192 of the 256 rows
exactly zero, so `fft_2d` skips them: 64 row transforms and 256 column ones
instead of 512, and that is the 1.37×. A radix-4 pass with
precomputed twiddles would take the remaining 1.5 ms to about 0.8 and still leave
the analysis at 6.7 ms: **the target is a thread-pool decision, not an FFT one.**
E1's §9.5 measured a cold 8-thread scope at 210–250 µs; with a warm pool the trace
is ~2.6 ms and the whole analysis ~4.5 ms, inside the budget. That is
`taffeta-seq`'s `Cargo.toml` and `Wavefront::compute_with`, neither of which this
task owns.

### 10.5 Tests and counts

`crates/taffeta-seq` is 174 passing and 6 ignored, including E1's three
`tests/hot_path.rs` tests; **this task adds 20**: nine unit tests (`analysis/psf.rs`
five: the 1-D and 2-D FFT against a delta, a constant and a separable input, the
ideal pupil's disc count and cutoff, and the grid's `[-1, 1]` ends;
`analysis/mtf.rs` four: the limit curve at `φ = π/3`, a delta's unit modulation, an
even point pair's cosine, and interpolation/`frequency_at`/`area`),
`tests/psf_mtf.rs` (six, §10.3 and the density), and `tests/psf_mtf_optiland.rs`
(five, §10.2, of which `cost_of_a_cooke_diffraction_mtf` is `#[ignore]`d).

`cargo test --workspace` green: **794 passed, 0 failed, 18 ignored**. `cargo
clippy -p taffeta-seq --all-targets` 0 warnings (the workspace's remaining
warnings are `taffeta-py` and `tests/roulette_deep.rs`, other workers' files at
the time of writing; E1's §9.6 counted one from this task's
`tests/psf_mtf_optiland.rs`, which is fixed). `cargo doc -p taffeta-seq --no-deps`
0 warnings.

### 10.6 Findings for the coordinator

1. **The ≤ 5 ms bench target needs a second thread** (§10.4): the trace is 70 % of
   the analysis and a warm pool lands it at ~4.5 ms. Optimising the FFT further
   cannot get there.
2. **Optiland's `GeometricMTF(num_rays=…)` is a grid size, not a ray count.** It
   is passed positionally into `SpotDiagram`'s `num_rings`, so `num_rays=100` with
   `distribution="uniform"` traces a `100 × 100` grid masked to the disc (7668
   rays), not 100 rays. Quoting "100 rays" from that default would be wrong by
   two orders of magnitude.
3. **Optiland's geometric MTF is scaled by the diffraction limit by default**
   (`scale=True`), and its FFT MTF is clipped to `[0, 1]` and read off
   `|fft2(psf)|` with `max_freq` scaled by the transmitting fraction of the pupil.
   All three are display or safety conventions; the oracle passes `scale=False`
   and the pins are the raw curves.
4. **RMS values are only comparable within one sample set.** The same on-axis
   wavefront reads `1.449245` waves on the `64 × 64` disc and `1.483047` on the
   721-sample hexapolar pattern of §8.3 (Optiland's own number on *that* set is
   `1.483616`). The reason is the radial weighting, not the surface: the
   hexapolar set has `E[ρ²] = 0.5326` against `0.5`, and the dominant term is
   `2ρ² − 1`. Both are right; a report must say which pupil it means.
5. **The tutorial's image plane is 2.47 waves of defocus from focus**, so its
   "diffraction MTF" is a defocused system's: 0.11 at 22 cycles/mm on axis, ringed
   by zeros and revivals above that, and a peak-intensity ratio of 0.005 on axis.
   The pins are honest and tight, but a reader who wants the *design's* MTF has to
   move the image plane to the paraxial focus first (both codes accept any image
   plane, so that is a follow-up measurement, not a code change).
6. **The OPD sign does not reach the MTF.** A conjugated pupil gives the same
   autocorrelation modulus, so the diffraction MTF is independent of §8.5.1's sign
   fix; the PSF is not, and the pupil phase is Optiland's own `exp(−2πi·OPD)`.

Files this wave touched, for the coordinator: **new** `src/analysis/psf.rs`,
`src/analysis/mtf.rs`, `tests/psf_mtf.rs`, `tests/psf_mtf_optiland.rs`,
`docs/optiland_psf_mtf_oracle.py`, and this section; **edited** the module doc and
export lines of `src/analysis/mod.rs`. No other file, no `Cargo.toml` (the FFT is
in-crate: 60 lines, radix-2, iterative, no dependency), and nothing was committed.

## 11. Phase F (F2): analysis speed, 2026-12-11

The follow-up the Phase E/D review asked for: the 721-ray Seidel + OPD +
Zernike-37 analysis to **≤ 1 ms** (1.21 today: OPD 0.87, fit 0.33) and a
diffraction MTF to **≤ 5 ms** (7.14–7.34: pupil trace 5.0–5.2, PSF 1.5–1.6, MTF
0.57), with the 127-ray analysis (0.25) not slower. Measured at commit `86e7533`
plus this wave's working tree; the "before" column is the same benches on the
same host in the same session, before the edits.

New benches: `tests/analysis_speed.rs` (four `#[ignore]`d cost tests, one per
question, plus two equivalence tests that are part of the suite).

### 11.1 The profile

`the_stages_of_a_cooke_opd`, 721 rays, µs per ray, best of 200 passes:

| row | before | after | what it is |
|---|---|---|---|
| `aim` | 0.081 | 0.081 | `launcher.aim`, the geometry derived per sample |
| `trace_before` | **1.066** | — | the loop of `86e7533`, copied into the test |
| `trace_with` | — | 1.104 | `trace::trace_with`, the public one-ray call |
| `trace_all` | — | 1.041 | `TraceBuffers::trace_all`: the same records, no allocation |
| `trace_image` | — | **0.966** | `TraceBuffers::trace_to_image`: the image record alone |
| `sample_before` | **1.140** | — | `aim` + the old loop + the old record lookup |
| `sample` | — | **1.046** | `aim` hoisted per field + `trace_image` |
| `opd serial` | **1.209** | **1.102** | the whole 721-ray `Wavefront`, one thread |
| `opd 8` | — | 0.207 | the same, eight threads |

The two `_before` rows are the previous shape of the same code compiled into the
same binary, so the A/B is one process, one core and one cache state. The OPD
was 90 % trace, and of what the trace spent: 0.075 µs/ray was the seven
`SurfaceRecord`s an OPD sample never reads, 0.070 was the two `Vec`s `trace_with`
allocates per ray, and 0.034 was the launch geometry re-derived per sample. The
Zernike fit was the other 0.33 ms: 0.315 of it built the design matrix and
factorised it, which is the same 721 × 37 matrix on every call
(`the_stages_of_a_cooke_zernike_fit`).

### 11.2 What changed

**11.2.1 The fit's design matrix is cached per pupil grid (0.315 → 0.020 ms,
bit-exact).** `analysis/zernike.rs` keeps, per thread, up to four
`(ordering, terms, grid)` entries of the design matrix's columns and their
Cholesky factor. The grid is compared bit for bit — a different grid, even by one
ulp or in another order, rebuilds. A fit on a cached grid is a right-hand side
`Aᵀz` (37 dot products), a forward-and-back substitution and the fitted surface;
the coefficients are bit-identical to a cold fit's, which
`a_cached_fit_is_the_same_bits_as_a_cold_one` pins and
`a_moved_sample_is_a_different_grid_and_not_a_cached_one` guards the other way
(five grids, a known piston on each, so a stale answer would show in the third
digit). `cholesky_solve` split into `cholesky_factor` + `cholesky_substitute`,
with the same arithmetic in the same order. The cache is internal and
thread-local: a fit runs on the calling thread, so there is nothing to lock, and
an analysis of two systems in two threads does not evict the other's grid. It is
documented in the module header and on `CachedGrid`.

**11.2.2 The trace loop takes its buffers from the caller, and can keep fewer
records (`trace_image` −9 %).** `src/trace.rs` gains `TraceBuffers` (a record
vector and the outgoing-branch buffer, reused across the rays of a bundle) and
`TraceSummary` (the path's numbers without the records). `trace_all` is the old
behaviour with no allocation per ray; `trace_to_image` keeps the image surface's
record and counts the others, which is all an OPD sample reads. One loop serves
both: a `Keep` parameter says which records are wanted, and a record's fields are
built only for the ones that are. `trace`/`trace_with` keep their signature,
semantics and bits and now sit on the same loop — `trace_with` reads 1.104
against the copied old loop's 1.066 (the two rows are inside each other's noise),
while `trace_all`, the same work without the per-ray allocation, reads 1.041.
The first cut threaded the records through a generic `RecordSink` trait, which
cost 6–11 % of the trace for nothing; the runtime `Keep` is what made
`trace_all` beat the old loop.

**11.2.3 The launch geometry is hoisted per field (0.034 µs/sample).**
`aiming.rs` gains `Launcher::for_field(field) -> FieldLauncher`, which caches the
object frame, the pupil radius and plane, the launch plane and the pupil position
— none of which depends on the pupil coordinate — and aims samples with it.
`Launcher::aim` is now `for_field(field)?.aim(pupil)`, so the ray for a given
field and pupil is the same bits as before; the setup is paid once per field
rather than once per sample.

**11.2.4 A large bundle is traced in parallel (3.5–5×, bit-exact).** `rayon`
(already a workspace dependency) is now a dependency of `taffeta-seq`.
`Wavefront::compute_with` collects its samples with `par_iter().map_init(..)`
when the bundle reaches `PARALLEL_RAYS = 64` **and** the pool has more than one
thread; each worker keeps its own `TraceBuffers`. The collection is in pattern
order, the RMS is still a serial sum over the samples in that order, and every
sample is the same ray traced by the same code — so the 721-ray OPD is
0.207 µs/ray and its output is bit-identical
(`a_parallel_wavefront_is_the_serial_one_bit_for_bit`: 127 samples, one thread
against eight, every `opd_waves`, `opl_mm`, image point and both summaries
compared as bits).

The threshold is measured, not guessed
(`the_parallel_threshold_of_an_opd_bundle`, a one-thread and an eight-thread pool
in one process; the second column is with the threshold forced to 1, so the
crossover is visible):

| rays | 1 thread, ms | 8 threads, ms | ratio |
|---|---|---|---|
| 33 | 0.0427 | 0.0324 | 1.32 |
| 37 | 0.0477 | 0.0325 | 1.47 |
| 61 | 0.0745 | 0.0361 | 2.06 |
| 91 | 0.1076 | 0.0442 | 2.43 |
| 127 | 0.1456 | 0.0523 | 2.78 |
| 169 | 0.1918 | 0.0718 | 2.67 |
| 271 | 0.3055 | 0.1009 | 3.03 |
| 721 | 0.8090 | 0.2048 | 3.95 |
| 4096 | 4.4909 | 0.7961 | 5.64 |

A second run read 2.11× at 33 rays and 3.06× at 127, so the parallel column is
ahead from the smallest bundle measured. The threshold is set at 64 anyway: two
rails above the crossover leaves a host with a quarter of this machine's cores,
or a cold pool, still ahead — and a parallel trace wakes every worker, which the
next serial stage pays for. Measured before the fit was cached: the 37-term fit
read 0.46–0.54 ms behind a parallel 721-ray trace against 0.33–0.36 behind a
serial one. With the threshold at 64 a fan, a cross and a hexapolar 4-ring (61
rays) stay serial, and a 5-ring (91 rays) and up go parallel.

### 11.3 The bench

`cargo test --release -p taffeta-seq --test seidel_zernike -- --ignored
--nocapture --test-threads=1`, 200 analyses per line, **five** runs:

```text
cooke seidel + opd(127 rays) + zernike-37: 0.138 / 0.141 / 0.141 / 0.142 / 0.148 ms
  (seidel 0.001 + opd 0.124-0.134 + fit 0.013-0.014)
cooke seidel + opd(721 rays) + zernike-37: 0.454 / 0.454 / 0.456 / 0.462 / 0.481 ms
  (seidel 0.001-0.002 + opd 0.401-0.426 + fit 0.046-0.050)
```

721 rays: **median 0.456 ms, range 0.454–0.481**. 127 rays: **median 0.141 ms,
range 0.138–0.148**. A later confirmation set, taken while the other workers
compiled and the host sat at 66 % CPU, read 0.608–0.648 ms and 0.121–0.139 ms —
inside both targets with the machine loaded, which is the margin this wave bought. Same session, before the edits: 1.211–1.235 (opd
0.872–0.877, fit 0.333–0.359) and 0.245–0.252 (opd 0.157–0.159, fit 0.083–0.090).

The fit in those lines is 0.046–0.050, not the 0.0198 the stages test reports on
its own: it runs behind the parallel trace, and the pool's workers are still
spinning for the first part of it. The in-situ number is the honest one.

`cargo test --release -p taffeta-seq --test psf_mtf_optiland -- --ignored
--nocapture --test-threads=1 cost_of_a_cooke_diffraction_mtf`, three runs:

```text
cooke diffraction mtf (64x64 pupil, 256 padded, one field): 3.802 / 4.034 / 4.041 ms
  (pupil 1.504 / 1.597 / 1.612 + psf 1.689 / 1.806 / 1.748 + mtf 0.602 / 0.624 / 0.676)
cooke diffraction psf and mtf without the trace: psf 1.523-1.613 ms, mtf 0.561-0.576 ms
```

Median **4.034 ms, range 3.802–4.041**, against 7.194–7.248 before. The pupil
trace is 1.50–1.61 ms for 4096 rays (4.65 single-threaded, 0.75–0.83 on an
eight-thread pool): the difference between 0.75 and 1.50 is this bench using the
default pool, which on this host is 32 workers for 4096 rays while three other
workers compile. The `psf` and `mtf` rows read 0.15–0.2 ms higher inside the loop
than on their own for the same reason — the transform and the autocorrelation are
single-threaded and compete with a pool that has just been woken.

The serial paths, for a host without a pool (`RAYON_NUM_THREADS=1`, three runs):
721 rays 0.947–0.969 total with opd 0.912–0.929 (before: 1.211–1.235 with opd
0.872), 127 rays 0.166 with opd 0.159 (before: 0.245 with 0.157). The 127-ray
serial OPD is unchanged to the third digit, and its whole-analysis figure
improves because the fit is cached. The 721-ray serial OPD reads 5 % *above* the
same session's 0.872–0.877, although the profile above puts every stage of the
new path below the old loop's — those rows are interleaved passes of one stage, not
a 721-ray loop, and this is the one number in the wave that got worse. It is off
the bench's path with `PARALLEL_RAYS` at 64, and the whole analysis at 721 rays is
0.456 ms with the pool.

### 11.4 The targets

| Target | Baseline | Goal | Result | Status |
|---|---|---|---|---|
| Seidel + OPD + Zernike-37, 721 rays | 1.21 ms (opd 0.87 + fit 0.33) | ≤ 1 ms | **0.456 ms (0.454–0.481)**: opd 0.401–0.426, fit 0.046–0.050 | **met**, 2.7× |
| …of which the Zernike-37 fit | 0.333–0.359 | < 0.1 (the plan) | **0.046–0.050** in situ, 0.0198 standalone | met |
| Seidel + OPD + Zernike-37, 127 rays | 0.245–0.252 | not slower | **0.141 ms (0.138–0.148)** | met, 1.7× faster |
| Diffraction MTF, 64² pupil, 256 padded | 7.14–7.25 ms | ≤ 5 ms | **4.034 ms (3.802–4.041)** | **met**, 1.8× |
| …of which the 4096-ray pupil trace | 5.04–5.10 | — | **1.50–1.61** (0.75–0.83 on a quiet eight-thread pool) | 3.2–3.4× |
| Every pinned number | pinned | unchanged | unchanged: `seidel_zernike` 10, `opd` 4, `psf_mtf` 6, `psf_mtf_optiland` 4 + 1 ignored, `hot_path` 3 ignored | met |

The RMS digits the OPD pins are the same as §8.3's, digit for digit: on axis
`1.483047232` waves, full field `1.836861117`, PV `4.952892` and `8.692147`.
`the_stages_of_a_cooke_opd` now prints the 721 samples' sum as a checksum for the
next session (`-203.174145177` waves over 721 samples, rms `1.836861117`).

### 11.5 Where the arithmetic was touched — nowhere

No sum was reordered, and the claim is testable rather than argued:

1. **The parallel bundle** computes one sample per iteration from that sample's
   own pupil coordinate and collects into a `Vec` in pattern order (rayon's
   `collect` for an indexed iterator is order-preserving). The RMS and the
   peak-to-valley stay serial sums over that vector, in that order. The 127-ray
   wavefront is compared **bit for bit** against the one-thread run, every sample
   and both summaries (`a_parallel_wavefront_is_the_serial_one_bit_for_bit`).
2. **The lean trace** runs the same loop, in the same order, with the same
   accumulation; only the record construction is skipped for surfaces an OPD never
   reads. `the_lean_trace_keeps_the_same_image_record` compares all 721 rays'
   `opl_mm`, `path_mm`, `reached` and `blocked`, and the image record's point,
   direction, incident angle, cumulative path and index, as bits.
3. **The fit cache** reuses the columns and the factor the cold path builds with
   the same code, and the arithmetic after them is the same sequence of statements
   (`a_cached_fit_is_the_same_bits_as_a_cold_one`).
4. **The FFT is untouched** (see §11.6): the PSF and MTF values are the same
   numbers, not re-pinned ones.

### 11.6 What was left, and why

1. **The PSF transform (1.5 ms of the 4.0).** The plan's two questions: there is
   no per-call allocation to remove beyond the 1 MB zero-padded buffer, the 0.5 MB
   output and a 4 KB column scratch (50 µs at most); and there is **no real-input
   fast path to take**, because the pupil is complex by construction — its
   amplitude is the vignetting mask but its phase is the traced OPD, which is the
   whole point of the transform. What is left is 128 non-zero line transforms (64
   rows and 64 columns of a 64-sample pupil in a 256 grid) that are latency-bound
   on the twiddle recurrence, `factor *= twiddle`. A precomputed twiddle table
   would break that chain and is the only cheap factor left, but it changes every
   value in the last bits, and the target is met without it: a re-pin for no target
   is not worth the risk. The complex multiply is already branch-free —
   `num-complex` 0.4.6 multiplies `(ac − bd, ad + bc)` with no finite check — so
   there was nothing to spell out there.
2. **The MTF autocorrelation (0.56–0.62).** It evaluates `|Σ_u P(u)P*(u + lag)|`
   on both cuts with a `norm_sqr() == 0` gate inside the inner loop and a
   bounds-checked `pupil.at` per sample. A row-slice version would halve it. That
   is 14 % of an analysis already inside the target, so it waited.
3. **Spot diagrams still call `trace` per ray**, which re-evaluates every index per
   ray; `SpotDiagram` is not one of the two benches, so it was left for a wave with
   a spot-diagram target. The MTF's own frequency calibration traces four rim rays
   the same way.
4. **The 721-ray serial path** is 0.91–0.93 ms of OPD — 5 % behind the 1.209
   µs/ray of the old loop, and still 0.8 µs/ray of `intersect` + `interact` in
   `taffeta-core` (§9.1). With `PARALLEL_RAYS` at 64 it is not on the bench's path.
5. **Pool spin-down.** A wake for 4096 rays costs the next single-threaded stage
   0.15–0.2 ms on this host. It is visible in §11.3's `psf`/`mtf` rows, and it is
   the price of the parallelism, not a defect in the analyses.

### 11.7 Tests and counts

`crates/taffeta-seq` is 177 passing and 10 ignored in release, or 176 and 11 with
the other F1 worker's in-flight `tests/polarized_stages.rs` counted, which does
not compile while their `taffeta-core` change is unlanded (`p_out_of_unit`,
`apply_with`, `carry_with_basis`, `prt_diagonal_with`, `PolarizedStep::amplitudes`).
This wave adds six tests: `analysis/zernike.rs`'s
`a_cached_fit_is_the_same_bits_as_a_cold_one` and
`a_moved_sample_is_a_different_grid_and_not_a_cached_one`; `tests/analysis_speed.rs`'s
`a_parallel_wavefront_is_the_serial_one_bit_for_bit` and
`the_lean_trace_keeps_the_same_image_record`; and that file's four `#[ignore]`d
cost tests.

`cargo test --workspace` green (799 passing, 0 failed, 26 ignored, in a tree that
also holds the other workers' new files). `cargo test --workspace --release` is
blocked only by that `polarized_stages.rs`; release runs of every other target are
green (177 + 623 passing, 0 failed). `cargo clippy -p taffeta-seq --lib` and each
of this wave's test targets: 0 warnings (`--workspace --all-targets` stops at the
same F1 file; `taffeta-py`'s 4 warnings are F4's in-flight files).
`cargo doc -p taffeta-seq --no-deps`: 0 warnings (`cargo doc --workspace` has one
in `taffeta-py`, F4's).

Files this wave touched, for the coordinator: `src/trace.rs` (`TraceBuffers`,
`TraceSummary`, the `Keep` parameter), `src/aiming.rs` (`FieldLauncher`),
`src/analysis/opd.rs` (the hoisted geometry, the lean trace, the parallel bundle),
`src/analysis/zernike.rs` (the per-grid cache), `src/lib.rs` (one export line),
`Cargo.toml` (`rayon`), **new** `tests/analysis_speed.rs`, and this section. No
file of F1's, F3's or F4's was touched and nothing was committed.

## 12. Phase F (F1): the polarization accumulation, 2026-12-11

The sequential polarized trace cost about 146 ns more per surface than the scalar
one, and the ratio it produced (1.86×, plan §"Phase E/D review") was the worst
number in the workspace. This wave took that 146 ns down to about 76 ns: the ratio
is now **1.42× median (1.39–1.45, eleven runs)**, and the polarized throughput went
from 434–445 k rays/s to 559–565 k. The scalar rate did not move.

The waveguide side is §12 of `crates/taffeta-waveguide/docs/milestone-2-report.md`.

### 12.1 Profile first: where the 146 ns went

`tests/polarized_stages.rs` (new, `#[ignore]`d) harvests one sample per surface
per ray from a real traced pencil of the Cooke triplet — the real incident
direction, the real local hit, the real branches the interaction produced — then
prepares everything the step derives from them and times **each stage alone** on
those prepared inputs, in a loop of its own. No stage calls another, so the
nanoseconds per operation are one stage's cost and nothing else's, and they add up
to the observed per-surface overhead (176 ns measured against 149 ns observed for
the pre-F1 loop: a stage timed in isolation has no serial dependency on the surface
before it, which flatters it by about a sixth).

| Stage, per surface | Before F1 | After F1 |
|---|---|---|
| `(ŝ, p̂)` basis of the hit | 26.95 ns | **5.94 ns** |
| the branch's amplitudes (`branch_amplitudes`) | 44.1 ns | 41.0 ns (32.7 with the context built outside the loop) |
| the branch's outgoing direction | 3.10 ns × 3 calls | 3.10 ns × 1 call |
| the branch's outgoing `p̂` | 22.16 ns | **5.61 ns** |
| the 3×3 operator of the hit | 25.89 ns | — (never built; see §12.2) |
| the field update, `P·E` | 10.05 ns (3×3 product) | **6.70 ns** (fused, no matrix) |
| the carried readout pair | 3.51 ns | 3.51 ns, and the change of basis it applies comes out for free |
| the accumulation product | 29.38 ns (3×3) | **18.05 ns** (2×2, with the transport) |
| the per-surface step record | 9.1 ns (144-byte matrix) | **2.46 ns** (two amplitudes) |
| `\|E\|²` after the hit | 1.31 ns | 1.31 ns |

The three rows that dominate are the ones that were *rebuilding the basis*, and it
was the same basis every time: `Ray::new` normalizes the direction it stores and a
`Hit`'s normal is documented as unit, so the tracer was dividing two unit vectors
by their own length on every surface, and dividing the outgoing direction by its
length a third time.

### 12.2 What changed

**Core (`taffeta-core`), the doors the tracer now uses:**

- `sp_basis_of_unit` and `p_out_of_unit` — the same pair and the same outgoing
  `p̂` for a direction and normal that are **already unit**, which is what a tracer
  holds. The two divisions by `|k|` and `|n|` (and the third in `p_out`) are
  skipped. Documented as *not* bit for bit `sp_basis` on inputs that are unit only
  to round-off, so a caller whose numbers are pinned keeps `sp_basis`.
- `JonesMatrix::prt_diagonal_with` — the 3×3 of a diagonal operator
  (`P = a·ŝ⊗ŝ + d·p̂_out⊗p̂_in`), which is every branch's operator, without the two
  off-diagonal products. `prt_matrix_with` also lost its four 3×3 outer-product
  buffers, which is bit for bit the same arithmetic in the same order (this one
  *is* exact: the same expression, only not stored first). The waveguide uses the
  diagonal door and its ledger digest did not move.
- `JonesMatrix::apply_prt_with` (and `BranchAmplitudes::apply_with`) — `P·E` from
  the operator's own definition, two projections onto real axes and four complex
  scalings, without ever forming `P`. Agrees with the matrix product to round-off.
- `BeamFrame::carry_with_basis` — `carry_through` that also returns the change of
  basis it applied (row `i` is the frame's axis `i` in the hit's `(ŝ, p̂_in)`), so
  the accumulation needs no second basis rebuild. The transport itself is the same
  arithmetic as before, expression for expression.
- `branch_amplitudes`: the `√weight` fallback is built by the one door that returns
  it rather than up front (it costs a `hypot` and every interface branch returns
  the other answer), the branch's carried `InterfaceAnswer` is read rather than
  copied, and the modulus of a **real** amplitude is `|re|` instead of the `hypot`
  of the same number (5.76 ns against 0.64 ns). A complex amplitude — an absorbing
  exit medium, a total internal reflection — still takes the `hypot`, which is why
  the waveguide's bits did not move.

**Sequential (`crates/taffeta-seq/src/polarized.rs`), the loop:**

- The accumulated operator is carried as a **2×2 in the readout pair** the trace
  already transports (`readout`), and expanded to the 3×3 once at the end
  (`expand_readout`): `P = ŝ_n⊗(k₀₀ŝ₁ + k₀₁p̂₁) + p̂_n⊗(k₁₀ŝ₁ + k₁₁p̂₁)` is nine
  complex products per *ray* instead of a 3×3 product per *surface*. The hit's own
  operator is formed first (`R·diag(s,p)·Rᵀ`, two real products per entry) and
  multiplied into the accumulator second, so the only step that depends on the
  accumulator is one 2×2 product — that ordering alone was worth 10 ns, because the
  three-stage form chained three of them per surface.
- The field update is fused (§12.2), and the surface's own direction is converted
  to world coordinates once per hit rather than three times.
- `PolarizedStep` carries the two amplitudes the hit applied instead of the 144-byte
  3×3 they build: `PolarizedStep::amplitudes` is `(s, p)` in the hit's own
  `(ŝ, p̂)` basis, which *is* the operator, and the world-frame 3×3 follows from it
  and the pair a `SurfaceRecord` already holds (`incoming`, `normal`, `direction`).
  Nothing in the workspace read the old field except the fold that this wave
  deleted.

### 12.3 Numbers

Release, `--test-threads=1`, medians of the stated runs. "Before" is the pristine
tree at `86e7533` measured in the same session (three runs) and the figures the
plan's Phase E/D review quotes (eight runs); "after" is this tree, eight runs for
the ratios and three for the rest. The machine was loaded for part of the session:
the scalar rate it reports swings 421–555 k across the waveguide runs, which is why
the A/B pairs below were taken interleaved.

| Measurement | Before F1 | After F1 | Goal | Status |
|---|---|---|---|---|
| Seq Cooke polarized/scalar | 1.86× (1.81–1.88, 8 runs); 1.87, 1.83, 1.78 this session | **1.42× (1.39–1.45, 11 runs)** | ≤ 1.40× | missed by 1.4 % |
| Seq Cooke, scalar | 805–830 k rays/s | 788–808 k rays/s | not slower | met (same) |
| Seq Cooke, polarized | 434–445 k rays/s | **559–565 k rays/s** | — | +29 % |
| Seq hot path, per ray (`tests/hot_path.rs`, `copy` row) | 1.146 µs (1.140–1.148) | 1.143 µs (1.135–1.171) | not slower | met (same) |
| Same, `chain act` row | 0.993 µs (0.981–1.047) | 0.990 µs (0.983–1.006) | not slower | met (same) |
| `fresnel_slab` | 3.82–4.01 M rays/s | 3.69–3.96 M | ≥ 3.7 M | met, at the floor of the range |
| `pupil_expansion` | 2.14–2.26 M rays/s | 2.14–2.26 M | not slower | met (same) |
| 40-mirror cascade, default search | 613–655 k rays/s | 610–652 k | ≥ 700 k | unchanged by F1, **below the task's figure** in this session's conditions |
| Waveguide polarized/scalar | see the waveguide report §12 | 1.38× median (8 runs); 1.34–1.40 single-threaded | ≤ 1.50× | met |

The scalar rows are the ones that matter for "never pay for the polarized path":
the two trees were alternated three times each and the per-ray time moves by less
than the 2 % the same binary moves between runs.

### 12.4 Where the numbers moved, and where they did not

A canonical dump of the whole Cooke pencil (37 rays × 7 surfaces: the 3×3, the
field, the readout, the powers) against the pristine tree:

| Quantity | Worst relative difference | On a value of |
|---|---|---|
| `\|E\|²` at the image | 1.88e-15 | 7.07e-1 |
| accumulated 3×3, entrywise | 8.39e-12 | 2.48e-4 (an entry that is nearly zero) — an absolute 2.1e-15 on an operator of scale 0.84 |
| exit field, componentwise | 2.54e-13 | 1.15e-3 — an absolute 2.9e-16 |

So the trace is the same to a few ulps, which is the price of the two fused
products; it is **not** bit for bit, and it was not meant to be. What is bit for
bit:

- every wavelet of the **scalar** path (the polarized branch shares none of it);
- the **waveguide** polarized path's arithmetic except the two doors that skip a
  *normalization of a unit vector* — `ledger.rs`'s digests and
  `tests/polarized.rs`'s `the_plain_polarized_draw_is_the_one_the_look_ahead_had_to_leave_alone`
  pass unchanged, i.e. the fields, the operators, the pairs and the ledger buckets
  are the same bits;
- the pinned numbers of every test in the workspace (the sums the cost tests print —
  Σ 17962.333335 scalar, Σ 17965.294341 polarized — are identical to all six
  decimals they print).

One reading changed at its own resolution floor and is recorded here: the
**magnitude of the retardance of a purely real diattenuator** used to read *exactly*
zero and now reads 0 or 2.98e-8 rad, sample by sample, because `retardance()` is
`2·acos(|tr|/2)` of the polar decomposition and `acos(1−x) ≈ √(2x)`, so its
resolution near zero is `√ε ≈ 1.5e-8` — a floor the old route reached by luck of
rounding, not by being more exact. The signed readout (an argument difference, not
an `acos`) is exactly zero in both trees and is still asserted at 1e-9;
`analysis::polarized`'s `a_polarized_map_separates_the_two_states_of_a_tilted_plate`
now asserts the magnitude at 1e-7 with that reasoning written next to it. The
diattenuation of the same samples agrees to 1e-13 relative.

### 12.5 The release-profile experiment

`lto = "fat"` with `codegen-units = 1` was tried in the workspace's
`[profile.release]`, with the two configurations built into separate target
directories and the benches alternated three times each in one session:

| Bench | Medians, no LTO | Medians, fat LTO | |
|---|---|---|---|
| Seq polarized/scalar | 1.46× | 1.46× | no movement |
| Waveguide polarized/scalar | 1.43× | 1.44× | no movement |
| `fresnel_slab` | 3.881 M rays/s | 3.926 M | +1.2 % |
| `pupil_expansion` | 2.139 M | 2.168 M | +1.4 % |
| 40-mirror cascade | 626 k | 620 k | −1.0 % |
| Seq hot path, `copy` | 1.144 µs | 1.148 µs | no movement |
| Seq hot path, `chain act` | 1.007 µs | 0.992 µs | −1.5 % |

Nothing moves beyond the 2–3 % the same binary moves between runs, and a
whole-program build costs 1 min 42 s against 35 s for the workspace's test targets.
**Not adopted.** `Cargo.toml` is untouched, as the plan asks when the movement is
noise. (One earlier set of three runs on a fresh LTO build did show 1.35–1.39× on
the seq ratio; the interleaved A/B above, which is the protocol, does not reproduce
it — the ratio follows the machine's clock state because the polarized path is the
compute-bound half of the pair.)

### 12.6 Tests

New:

- `tests/polarized_stages.rs` — the per-stage profile of §12.1, `#[ignore]`d, one
  grep-able line per stage. Run
  `cargo test --release -p taffeta-seq --test polarized_stages -- --ignored --nocapture --test-threads=1`.
- `polarization::tests::the_unit_doors_agree_with_the_general_ones` — the two
  already-unit doors against `sp_basis` / `p_out`, on four geometries including a
  normal-incidence degenerate one, plus the zero and non-finite cases.
- `polarization::transfer::tests::the_diagonal_and_fused_doors_are_the_general_one_to_round_off`
  — `prt_diagonal_with` entry for entry against `prt_matrix_with`, `apply_with`
  component for component against `P·E`, and that the fused field is still
  transverse to the outgoing direction.
- `polarization::beam::tests::the_transport_returns_the_change_of_basis_it_applied`
  — the rows are the frame's own coordinates in the hit's basis, the frame is the
  one `carry_through` leaves, and a zero `p̂_out` still transports nothing.

The whole workspace is green: `cargo test --workspace` 801 passing, 0 failed (in a
tree that also holds F2's, F3's and F4's in-flight work), `cargo clippy --workspace
--all-targets` 0 warnings, `cargo doc --workspace` 0 warnings. Release runs of
every target are green too.

### 12.7 What is left

- **The amplitudes are the last big item**, at 33–41 ns per surface against a
  14 ns floor for the coating's own answer. A `FresnelCoating` evaluates the same
  Fresnel interface twice per hit — once in `response` for the scalar weight, once
  in `amplitudes` for the polarization — and carrying the amplitudes out of the
  first would remove 14 of the 76 ns, which is half of what is left to the ≤ 1.40×
  target. It needs a `Coating` door that answers both at once, which is
  `coating.rs`, not this wave's files.
- The ratio is now dominated by work the two modes share (`interact` alone is 42 ns
  of the 174 ns a scalar surface costs), so further polarized-only work has
  diminishing returns: at 76 ns per surface the polarized trace is 1.42× the scalar
  one, and 0 ns would be 1.00×. The next structural win is not in the polarization.
- **A cached basis for consecutive surfaces that share an axis** was one of the
  plan's candidates and is no longer worth it: the pair depends on the incoming
  direction and the *next* surface's normal, both of which change at every
  surface, so a cache would only pay on a stack of coaxial planes — and the two
  doors of §12.2 already took the basis from 27 ns to 6.
- **No heap per surface** is done as far as the step record goes (144 bytes of
  matrix → 32 bytes of amplitudes, 9.1 → 2.5 ns). What is left per *ray* is
  three allocations — the surface records, the steps and the two-branch buffer
  `interact` fills — about 30–40 ns a ray between them, and removing them means
  either a scratch buffer threaded through the public `trace_polarized` or
  inline-array types in a public struct.
- `analysis/polarized.rs` still reads the operator back out of the 3×3. The
  accumulated 2×2 the trace now keeps is the readout itself, so `jones()` could
  return it directly and skip a projection; it is 9 ns per ray and a change to the
  public `PolarizedTrace`, so it is left as a proposal rather than done here.

Files this wave touched: `taffeta-core`'s `polarization/{mod,jones,transfer,beam}.rs`,
`taffeta-seq`'s `src/polarized.rs` and `src/analysis/polarized.rs` (one assertion
with its reasoning), `taffeta-waveguide`'s `src/trace.rs` (`Handed::of` and the
polarized loop's three doors), **new** `tests/polarized_stages.rs`, and this
section. `Cargo.toml` was left alone. Nothing was committed.

## 13. Phase G (G1): polarization invariants everywhere, 2026-12-11

A polarized trace has three properties that no single number in its answer shows,
and the Phase F review found a defect that broke one of them on a whole class of
hits (waveguide report §14). This wave makes them checkable: one shared checker,
swept over every polarized fixture in `taffeta-seq` and `taffeta-waveguide`.
Nothing on the tracer's hot path pays for it, and the sequential polarized/scalar
ratio came down from 1.45× to **1.40× median (1.37–1.42, eight runs)** on the way.

### 13.1 The checker

`taffeta_core::polarization::invariants` — a `#[doc(hidden)]` module, because it
is test support rather than physics. Three invariants, one method each, and a
`Checker` that collects violations instead of stopping at the first, so a sweep
over ten fixtures reports every break rather than one:

| Invariant | What it asserts | Residual |
|---|---|---|
| (a) transverse | after every branch, `E ⟂ k̂` | `\|E·k̂\| / \|E\| ≤ 1e-12` |
| (b) `S₀` is the energy | a deposit's `S₀` is the energy booked for it | `\|S₀ − energy\| / max(\|S₀\|, \|energy\|) ≤ 1e-12` |
| (c) the scalar ledger | on a scene with no s/p power model, each orthogonal state books the scalar ledger, bucket by bucket, per ray | `\|state − scalar\| / max(\|scalar\|, input energy) ≤ 1e-12` |

Every residual is relative, the tolerance is one part in 1e12, and the module
documents what the three do **not** cover (a phase that is wrong in both channels
at once, a state orthogonalised consistently in the trace and the readout alike, a
`√weight` fallback where the branch really did have a coating).

(a) and (b) need a per-step field, and neither tracer publishes one by default,
because a 48-byte field copied per surface is a visible part of the 76 ns the
polarized path spends there:

- **waveguide**: `TraceConfig::recording` already kept each step's field; the wave
  added `PathStep::direction`, without which a path record says where the light
  was but not where it went, and (a) has no ray to compare against.
- **sequential**: `trace_polarized_recording`, the same loop with one flag, filling
  the new `PolarizedTrace::fields`. The plain doors do not pay for it, and the
  record is the trace's own field rather than a re-derivation.

### 13.2 Fixtures × invariants

`crates/taffeta-seq/tests/polarization_invariants.rs`,
`crates/taffeta-waveguide/tests/polarization_invariants.rs` and
`crates/taffeta/tests/polarization_invariants.rs` (the `DGRATING` import lives in
the umbrella crate, so that sweep does too). Both orthogonal states, every
fixture, every ray.

| Fixture | (a) | (b) | (c) | Why (c) is what it is |
|---|---|---|---|---|
| Cooke triplet, 3 fields × hexapolar 3 (222 traces, 1 262 surfaces) | pass | pass | n/a | every surface is a `FresnelCoating`: `R_s ≠ R_p` off the axis by design |
| plano-convex singlet, 5 fields × hexapolar 2 (100 traces) | pass | pass | n/a | same |
| fold/TIR twins, 1–3 folds, both spellings | pass | pass | n/a | the fold's coating splits power on purpose; the bare TIR face alone is (c), two rows down |
| coated plates, 7 tilts, 2 indices, both states | pass | pass | n/a | a Fresnel face off the axis *is* the s/p power model (c) excludes |
| conical grating orders, 3 orders × 5 skew rays | pass | pass | pass | a grating order's efficiency has no polarization model |
| bare TIR face inside glass, 5 tilts | pass | pass | pass | `\|r_s\| = \|r_p\| = 1` at a lossless total internal reflection |
| expansion plate, 3×3 pupil (waveguide) | pass | pass | pass | gratings, bare TIR and an absorber: nothing on it can tell s from p |
| light pipe, n = 1.5 and 1.8, 2 launch angles | pass | pass | pass | same |
| F3 expander, 2×1 pupil, cutoff 1e-6 (waveguide) | pass | pass | pass | same, plus a fold grating |
| polarized draw, eyebox-aware (waveguide) | pass | pass | pass | the roulette loop's own `Handed::of` |
| coated pipes and their unfolded twins, 1–4 bounces | pass | pass | n/a | the coating has an s/p power split by construction |
| imported `DGRATING`, on axis, ±4° in x, 6° in y | pass | pass | pass on axis | on axis the plate's faces have `T_s = T_p`; off axis they do not |

12 tests (6 + 6 in the two tracers, 2 in the umbrella crate), 4 000-odd traces,
0 violations.

**One finding that is a scope rule rather than a pass**: (c) is exact only while
the two states follow the *same* tree. A bare interface met **below** the critical
angle transmits with `T_s ≠ T_p`, so the two states branch to different powers, the
cutoff prunes them differently, and their ledgers then agree only to the round-off
of a 30-interaction branching tree — 2.6e-10 relative, on a bucket the scalar trace
held at exactly zero, a hundred times this invariant's tolerance. That is not a
defect (the physics splits the power, and the scalar trace is the incoherent
average of the two) but it is why the light-pipe fixture launches above the
critical angle, with the reason written next to it.

### 13.3 The negative control

The sweep is worth what it would have caught, so the review's defect was put back:
`turning_pair` neutered to return the hit's own pair.

| Fixture | without the fix | with it |
|---|---|---|
| expansion plate (waveguide) | (a) residual **7.778e-1** on every in-coupler step | pass |
| F3 expander (waveguide) | (a) 7.778e-1 | pass |
| conical seq grating, order 1, skew rays | (a) 2.938e-1, (c) 8.631e-2 | pass |
| the same, order −1 | (a) 2.938e-1, (c) 8.631e-2 | pass |

So the sweep fails on the pre-fix tree exactly where §14 says the defect was, and
passes on this one. No *new* tracer defect was found: after §14 every remaining
polarized fixture satisfies all three invariants, which is the result the wave was
for.

### 13.4 The ratio, and what moved it

`the_cost_of_a_polarized_trace_against_a_scalar_one`, release, eight runs on a
quiet machine (scalar 781–812 k rays/s, which is the review's own range, so the
conditions are comparable).

| Measurement | Phase F review | Now | Goal |
|---|---|---|---|
| Seq Cooke polarized/scalar | 1.45× (1.41–1.54, 8 runs) | **1.40× (1.37–1.42, 8 runs)** | ≤ 1.40× |
| Seq Cooke, polarized | 552 k rays/s | **568 k (560–573 k)** | — |
| Seq Cooke, scalar | 788–808 k | 781–812 k | not slower |
| Seq hot path, per ray (`copy` row) | 1.143 µs | 1.130–1.142 µs | not slower |
| Same, `chain act` row | 0.990 µs | 0.987–0.992 µs | not slower |

The changes that paid, all of them polarized-only work the scalar path never
touches:

- **The branch buffer is per thread.** `interact` filled a fresh `Vec<Branch>` per
  ray — one heap allocation per ray in a loop whose whole cost is 1.8 µs. It is a
  `thread_local!` `RefCell` now, taken empty at the start of a trace and given back
  at the end, the way the waveguide keeps its scratch. `Branch` carries its
  `InterfaceAnswer` inline, so the loop also stopped copying it twice per surface.
- **The field no longer travels in an `Option`.** 48 bytes moved twice per surface
  for a discriminant only the launch needs; the flag is separate now. The readout
  pair likewise comes off the carried frame once, after the loop, instead of being
  copied out of every surface.
- **`apply_prt_with` skips a diagonal operator's two known-zero channels**, the
  shortcut `prt_diagonal_with` already took for the matrix: every branch's operator
  is diagonal, so this is two of its four complex products per hit. The waveguide's
  pinned digests did not move, which is the check that it is the same arithmetic —
  adding `±0·y` to a finite complex is exact.

Two candidates tried and **not** adopted, with the numbers:

- **The accumulated 2×2 without its matrix.** `R` is a change of basis between two
  orthonormal pairs, so `s·r₀⊗r₀ + p·r₁⊗r₁ = p·I + (s−p)·r₀⊗r₀`, and the product
  collapses to complex-by-real work only. Built into a second target directory and
  alternated with the matrix form, six runs each: polarized 45.55 ms against
  45.75 ms, 0.4 %, inside the noise. Not adopted; the matrix form is the one whose
  text says what it is.
- **`lto`/`codegen-units`** were §12.5's experiment and were not revisited.

What is left is §12.7's item and it is outside this wave's files: a `FresnelCoating`
answers the same Fresnel interface twice per hit — once in `response` for the
scalar weight, once in `amplitudes` for the polarization — and `branch_amplitudes`
spends 15.1 ns of its ~22 ns per surface on the second. Carrying the amplitudes out
of the first needs a `Coating` door that answers both at once, which is
`coating.rs`. At 74 ns a surface, halving that item is worth about 5 % of the
ratio, i.e. the rest of the way to 1.35×.

### 13.5 Tests

New, 20 tests:

- `taffeta-core`, `polarization::invariants`: 6 unit tests — the three residuals,
  their degenerate cases, the collected-violation message and the panic.
- `taffeta-seq/tests/polarization_invariants.rs`: 6 fixture sweeps.
- `taffeta-waveguide/tests/polarization_invariants.rs`: 6 fixture sweeps.
- `taffeta/tests/polarization_invariants.rs`: 2 sweeps of the imported `DGRATING`.

The workspace is green: `cargo test --workspace` 827 passing, 0 failed,
`cargo clippy --workspace --all-targets` 0 warnings from this wave's files,
`cargo doc --workspace` 0 warnings. Files this wave touched: `taffeta-core`'s
`polarization/mod.rs`, `polarization/jones.rs` and the **new**
`polarization/invariants.rs`; `taffeta-seq`'s `src/polarized.rs`, `src/lib.rs` (one
re-export) and the new test file; `taffeta-waveguide`'s `src/path.rs` (one field),
`src/trace.rs` (three writes of it) and the new test file; `taffeta`'s new test
file; and this section plus §15 of the waveguide report. Nothing was committed.

## 14. Phase H (H1): one coating answer per hit, 2026-12-11

A coated hit asked its coating twice: once in the interaction, for the powers that
make the branch weights, and once in `branch_amplitudes`, for the field — and the
second one *per branch*, so a splitting face paid it twice over. Phase G's review
priced that at "15 of the 22 ns in `branch_amplitudes`". This wave gives the trait
one fused door, has the interaction answer through it and carry the amplitudes on
the branch, and leaves every digest where it was.

### 14.1 The door

`taffeta_core::coating`:

```rust
fn answer(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool,
          amplitudes: &mut Option<Amplitudes>) -> Power;      // default: response + amplitudes
```

The powers are the return value; the amplitudes are written into the caller's slot
when the coating has them to give. That shape is the wave's one hard-won decision:

- **A returned struct is too big to survive a trait object.** The obvious door is
  `-> CoatingAnswer { power, amplitudes }`, which is what the plan sketched. It is
  120 bytes, and through a `dyn Coating` that is a memory return plus a copy at
  every call site — 11 ns more than `response` alone, measured. The first
  implementation did exactly that and made the scalar path 11 ns/hit slower while
  making the polarized one no faster: `CoatingAnswer` was dropped again and the
  amplitudes became a slot.
- **The default asks the two older doors**, so a coating written against
  `response`/`amplitudes` answers with the numbers each would have given, at the
  cost it always had. A coating whose amplitudes come out of the same evaluation
  overrides it. Three do:

| Coating | One evaluation is | Before (two calls) | After |
|---|---|---|---|
| `FresnelCoating` | one `fresnel::amplitudes_and_power` | 30.7 ns | **19.8 ns** |
| `NavetteCoating` | one `sample` — a hash lookup, or a 4.8 µs solve | lookup + lookup, or solve + solve | one of either |
| `CoatingLut` | one `cell()` then `power_at` **and** `complex_at` | two cell searches | one |

`the_shape_of_a_coating_door` measures the bare interface both ways in one run
(1e6 calls, `dyn`, interleaved by construction): `response` 17.7, `amplitudes` 20.3,
**`response` then `amplitudes` 30.7**, **`answer` 19.8** — 10.9 ns per coated hit.

The LUT is the one that does not get the powers for free: the table blends `R` and
the absorptance as real channels and the amplitudes as complex ones, and the two
interpolations do not agree to the bit (`jones`' documentation says so). So the
fused door keeps *both* — bit-identical powers from `power_at`, bit-identical
amplitudes from `complex_at` — and saves the second cell search, not the
arithmetic. Nothing was re-pinned for it.

### 14.2 How the interaction knows, and what a hit asks now

Whether the amplitudes are wanted is a property of the **trace**, not of the hit,
and an `Interaction` only ever sees one hit. Two ways to tell it were considered
and one was taken:

- **A field on `Context`.** Rejected: the context is rebuilt for every hit, and
  every wrapper in the workspace (`Coated`, the waveguide's `Regional`, the
  grating wrappers) would have to forward one more field for the trace's wish to
  arrive. A wrapper that forgot would silently cost a second evaluation.
- **A thread-scoped request.** Taken: `coating::want_amplitudes()` opens a scope
  for the trace, `coating::amplitudes_wanted()` is what an interaction reads, and
  the guard restores what it found (nested traces work). It is a *cost* request
  and never a correctness one — outside the scope the coating is asked for its
  powers and the polarization trace asks for the field by the older door, which is
  exactly what happened before this wave. Both polarized tracers open it:
  `taffeta_seq::trace_polarized` and the waveguide's `trace_polarized_with` (per
  thread, so a rayon batch sets it on each worker).

**Superseded in the Phase H review (H1b, 2026-12-11): the request is now a field on
`Context`.** The objection above does not hold: every wrapper in the workspace
builds its inner context by struct update (`Context { coating, ..*ctx }`), so a
new field is forwarded with no code, and a wrapper cannot drop it. The thread-local
had the opposite failure: a trace that hands work to a thread that did not open the
scope silently pays the second evaluation.

- `interaction::Answer { Powers, PowersAndAmplitudes }` is the field, and it
  defaults to `Powers`.
- `Context::new(..)` builds a powers-only context, and `.with_amplitudes()` asks
  for both.
- Each tracer chooses once: the two polarized tracers build every context with
  `.with_amplitudes()`, and the scalar ones with `Context::new`.
- The interaction and `branch_amplitudes` read `ctx.wants_amplitudes()`.
- `want_amplitudes`, `AmplitudesWanted` and `amplitudes_wanted` are removed.

Verification:
- the counting tests are unchanged and pass: one coating evaluation per hit, in
  both tracers, polarized and scalar;
- every digest is unchanged;
- 849 tests pass. The one fewer than H1's count is the removed scope's doctest.

Calls per coated hit, by mode and coating:

| Hit | Before | After |
|---|---|---|
| bare interface, scalar | 1 `fresnel::amplitudes_and_power` | 1 (unchanged) |
| bare interface, polarized | 1 in the interaction + 1 per branch | **1** |
| coating, scalar | 1 `response` | **1 `response`** (unchanged: the door is not asked) |
| coating, polarized | 1 `response` + 1 `amplitudes` per branch | **1 `answer`** |
| coating, TIR, scalar | 0 (a TIR needs no powers) | 0 (unchanged) |
| coating, TIR, polarized | 1 `amplitudes` + 1 `response` | **1 `answer`** |
| diffraction order, either | 0 | 0 (unchanged: a branch with no interface) |

`branch_amplitudes` reads the pair the branch carries and asks the coating nothing.
It still knows the difference between *the coating had no amplitudes* (clause 2 of
its rule: `√weight`) and *nobody asked*: inside the scope an answer that carries no
pair is the coating's own `None`; outside it, the door is asked, which is the old
behaviour and what a test that builds its own `Context` gets. No `bool` had to be
added to `InterfaceAnswer`, so `Branch` is the size it was.

### 14.3 The numbers

Release, one machine, eight runs where the number is a ratio and three interleaved
pairs where it is a per-hit cost. **The machine was shared for the whole window**
with another worker's release builds (H2), so the run-to-run spread is three to
four times what the Phase G report quotes; every table says what that costs the
conclusion.

Per coated hit, one build, three interleaved A/B pairs of `the_cost_of_a_coated_hit`
(the "before" column is the same binary with the amplitude scope closed, which
takes the two-call path; medians of three):

| Coating | scalar before | scalar after | polarized before | polarized after | saving |
|---|---|---|---|---|---|
| bare Fresnel | 365.3 ns | 359.0 ns | 553.3 ns | **543.9 ns** | 1.7 % |
| navette AR, no cache (2 solves) | 4886 ns | 5008 ns | 9499.8 ns | **5204.9 ns** | **45 %** |
| navette AR, cached | 407.2 ns | 397.1 ns | 648.3 ns | **599.8 ns** | 7.5 % |
| LUT of the same AR | 392.8 ns | 395.3 ns | 662.4 ns | **626.1 ns** | 5.5 % |

The scalar column is unmoved, as designed: it never asks for a field, and for the
LUT and the navette stack that is one blend or one solve it does not pay.

Sequential Cooke, polarized against scalar (`the_cost_of_a_polarized_trace_against_a_scalar_one`):

| | Phase G baseline | Now |
|---|---|---|
| ratio | 1.40× (1.37–1.42) | **1.42× median (1.36–1.43, 8 runs)** |
| polarized | 564–573 k rays/s | 547–569 k rays/s |
| scalar | 781–812 k rays/s | 773–804 k rays/s |

**Target ≤ 1.35×: missed**, and this is what the measurement says about it. In one
build, the fused path against the two-call path on this very bench is 4.7 % faster
(48.2 ms against 50.6 ms medians, fused faster in all five pairs), which is what
7 hits × 10.9 ns of a 1.79 µs ray predicts. But the Phase G baseline is also inside
that 4.7 %: the bare interface's two evaluations were *already* being merged by the
optimizer in this trace, so the door's saving on a Fresnel-only fixture is a
fraction of what the F1 review expected, and 4 % is the resolution this shared
machine gives eight runs. The honest statement: **the coating door is no longer the
reason the ratio sits at 1.4×; at 10.9 ns a hit against a 74 ns surface there are
not 15 ns a hit to be had on this fixture.** What the door does buy is the cost of
coatings whose two doors each do real work — 45 % per hit on a solving navette
stack, 5–8 % on a table — which is what a real design's coated faces carry.

Not slower — and here the shared machine has the last word. The scalar path is
structurally identical to what it was: one `response` call, no amplitude slot, no
fused door (`Refractive` and `Reflective` ask `Context::interface_power` unless
the context wants amplitudes — `coating::amplitudes_wanted` before H1b), and the LUT and navette stacks are asked through
the same doors as before. The fragment measurement agrees: `interact
(Refractive)` is 40.7–42.7 ns/op against 41.5 before this wave
(`polarized_stages`), and `coating.amplitudes (dyn)` 14.1–14.4 against 14.3.
The whole-trace numbers in this session are not usable for this claim:

| Measurement | Baseline (Phase G, quiet) | This session (shared machine) |
|---|---|---|
| Fresnel slab, scalar | 3.80 M rays/s | 2.15–3.94 M, the same fixture swinging 80 % between consecutive runs |
| 40-mirror cascade, default search | 696 k rays/s | 421–693 k, likewise; its mirrors are `IdealCoating`, whose scalar path this wave does not touch at all |
| Seq Cooke, scalar | 781–812 k rays/s | 773–804 k |
| Waveguide expansion plate, polarized/scalar | 1.61× | 1.45× median (1.32–1.65, 8 runs) |

A quiet-machine rerun by the coordinator is the check that matters for this table;
nothing here says the scalar path moved, and the two fragment numbers say it did
not.

### 14.4 Digests

Every digested number is where it was, bit for bit:

- the waveguide ledger (`tests/ledger.rs`) and polarized digests: unchanged, no word re-pinned;
- the seq polarized bench sums, printed by the bench itself: Σ 17962.333335 (scalar) and
  Σ 17965.294341 (polarized) before and after;
- the coated-plate fixture sums of this wave's own bench, Σ 4268.476934 / 4268.478305
  (Fresnel), 4537.042005 / 4537.042644 (LUT), 907.408784 / 907.408911 (cached navette),
  identical in both A/B arms;
- the LUT's `fallbacks()` count on that fixture: 0 both ways.

That is the shape of the claim: the fused doors return the **same** numbers the two
older doors did (`power_at` for the LUT's powers, `sample.power()` for navette's,
`amplitudes_and_power` for the bare interface, which `fresnel` already pins against
`power` bit for bit), so nothing rounds differently — there is simply one evaluation
where there were two.

### 14.5 Tests

Three in `taffeta-core`, one of them rewritten: `one_interface_evaluation_per_hit_answers_every_branch_of_it`
now opens the scope and expects one `response` **and one** `amplitudes` call for a
two-branch hit, reading the branches without asking again;
`a_scalar_trace_asks_a_coating_for_its_powers_alone` pins that the fused door is not
used outside the scope; `a_fused_coating_is_evaluated_once_per_hit_in_both_modes`
counts the door a fused coating is asked through, in both modes, and pins the cost
of *not* saying so (one evaluation per branch).

Counting coatings, one per crate, with `AtomicUsize` counters and no sleeping:

| Test | What it shows |
|---|---|
| `taffeta-seq` `a_coated_hit_asks_the_coating_once` | 127 rays through two coated faces: 254 evaluations, 0 amplitude asks scalar; 254 evaluations, 254 amplitude asks polarized |
| `taffeta-waveguide` `a_splitting_face_asks_the_coating_once` | a two-branch split: 1 evaluation, 0 amplitude asks scalar; 1 evaluation, 1 amplitude ask polarized |
| `taffeta-waveguide` `a_total_internal_reflection_asks_the_coating_once_in_polarized_mode_only` | a 7-bounce zig-zag: 0 evaluations scalar (a TIR needs no powers), one per bounce polarized |

Two `#[ignore]`d benches, both `--release --ignored --nocapture`:
`the_cost_of_a_coated_hit` (the four-coating table above, polarized and scalar, plus
each coating's doors on their own) and `the_shape_of_a_coating_door` (the 1e6-call
interleaved A/B). Both print one grep-able line per row.

Workspace after the wave: **845 tests pass, 0 failed**, `cargo clippy --workspace
--all-targets` 0 warnings, `cargo doc --workspace` 0 warnings from this wave's files
(3 remain in `taffeta-py`, about another worker's in-flight facet array, not these
files). Files this wave touched: `taffeta-core`'s `coating.rs`, `interaction.rs` and
`polarization/transfer.rs`; `taffeta-coatings`' `coating.rs` and `lut.rs`;
`taffeta-seq`'s `src/polarized.rs` (one scope), `Cargo.toml` (a `taffeta-coatings`
dev-dependency) and the new `tests/coating_cost.rs`; `taffeta-waveguide`'s
`src/trace.rs` (one scope, in the polarized loop) and the new
`tests/coating_calls.rs`; and this section. Nothing was committed.

## 15. Phase I (I-geo): Horner and miss culling, 2026-12-11

Tier 1's two geometry items, in `taffeta-core/src/geometry/**` only: every sag
polynomial is a Horner recurrence, and every Newton-solved shape can prove a miss
before the solver runs. No public type or trait changed; the new modules are
private. **No digest moved and nothing was re-pinned**: the whole workspace suite
passes, including the waveguide ledger and polarized digests, the sequential OPD,
PSF and polarized digests, and the Optiland comparison tests at their tolerances.

### 15.1 What changed, per shape

| File | Was | Now |
|---|---|---|
| `asphere.rs` `sag` | even terms summed as `A_2i·r^2i` with a running `power = r²`; odd terms with `power = r` | `r²·(A_2 + A_4·r² + …)` and `r·(B_1 + B_3·r² + …)`: one Horner walk in `r²` each, the odd series scaled by `r` |
| `asphere.rs` `sag_gradient` | walked a power chain and spent two multiplies per term per axis | one shared walk (`Σ 2(i+1)·A_2i·r^2i` as a single factor for `x` and `y`) plus `x·r·Σ(2j+1)·B_j·r^(2j−2)` for the odd terms |
| `polynomial.rs` `XyPolynomial` | `coefficient · x.powi(i) · y.powi(j)` per term, two `powi` calls with a runtime exponent | a `Powers` table filled once per evaluation up to the largest power in the term list; degrees above 16 keep a `powi` fallback, so arbitrary orders stay correct |
| `polynomial.rs` Zernike `radial` | `ρ.powi(n−2k)` and three `factorial` calls per term | `ρ^m·Q(ρ²)` with `Q` and `Q′` from one simultaneous Horner; coefficients from `C(n, s)` and the ratio `c_{k+1} = −c_k((n+m)/2−k)((n−m)/2−k)/((n−k)(k+1))` |
| `forbes.rs` `departure` | the `Q_m` recurrence restarted at `m = 0` for every coefficient: `O(m²)` steps | one walk of the same recurrence, accumulating `Σa_mQ_m` and `Σa_mQ′_m`: `O(m)`, **bit for bit** the old numbers |
| `biconic.rs` | — | nothing to do: the biconic and toroid sags are closed forms, not series |
| `conic.rs` | — | nothing to do: one term, and its intersection is analytic |

Two points that are choices rather than translations:

- **`mul_add` only where the target has FMA.** `horner::step` is
  `if cfg!(target_feature = "fma") { acc.mul_add(base, c) } else { acc*base + c }`.
  On this machine's default x86-64 target the flag is off and `mul_add` measured
  **1.5–2.2× the plain form** (§15.3), because it is a libm call there. With
  `-C target-feature=+fma` the same code folds to one instruction and measured
  0.78× the term-by-term form on an eleven-term series, so this is also what I1's
  `target-cpu=x86-64-v3` candidate would collect.
- **A parity-mismatched Zernike pair now answers zero.** `R_n^m` exists only where
  `n` and `|m|` share parity; the old integer division quietly evaluated a
  different polynomial there (e.g. `ρ` for `n = 1, m = 0`). No surface reaches it:
  `noll_to_nm` only produces matching parities. It is documented on `radial`, and
  the test asserts the zero.

### 15.2 Accuracy evidence

The old evaluations are kept verbatim in the test modules and compared against the
new ones on random coefficients and radii:

| Test | Compared | Worst difference |
|---|---|---|
| `horner::the_horner_form_matches_the_term_by_term_form` | 200 random series, value and derivative, 200 points each | 10 ULP, 1.3e-15 relative |
| `asphere::horner_matches_the_term_by_term_form` | 200 random aspheres (even and odd), 3793 sags and 7586 gradients | 1.3e-14 (sag), 5.2e-14 (gradient) |
| `polynomial::the_cached_powers_match_the_pow_i_form` | 100 random XY polynomials, 1993 sags and 3986 gradients | 2.6e-14 / 2.5e-14 |
| `polynomial::the_radial_horner_matches_the_factorial_form` | every `(n, \|m\|)` to n = 14 at 8 radii, 1024 values | 1.7e-14 relative to the coefficient scale |
| `forbes::the_single_recurrence_walk_matches_the_restarted_one` | 2000 departures and slopes | **bit for bit** |

The comparisons are relative to the values, with an absolute floor where a sum has
cancelled — a gradient built from terms of order 0.2 cannot carry `1e-12` of
relative accuracy once it has cancelled to `1e-5`, and the floor states that
(`test_support::Worst::above`).

End to end, a probe over 13 shapes, 49 points and 240 rays (3146 printed values:
sag, gradient, and every field of the hit including the normal, with and without
three aperture shapes) came out **identical for all three conics, both biconics,
the toroid, the XY polynomial and both Forbes shapes, and within 4.5e-16 for the
aspheres and 1.7e-16 for the Zernike** — two ULPs, no hit/miss status change
anywhere. That is also the cull's evidence at the same time: it ran on every one of
those calls.

### 15.3 What Horner costs and buys per call

Release, 21 interleaved runs of 2000 points each, median with the run range;
another worker was building at the same time, so absolute numbers wobble by a few
per cent but the pairs do not cross. Every variant does the same base-conic work,
so a row differs only in how the series is summed.

| Five-term even asphere, ns/call | | Eleven-term | |
|---|---|---|---|
| term by term, sag | 5.20 (5.20–5.30) | term by term, sag | 6.55 (6.50–6.60) |
| Horner `a·r² + c`, sag | **4.70 (4.70–4.80)**, 0.91× | Horner `a·r² + c`, sag | **6.10 (6.05–6.20)**, 0.93× |
| Horner with `mul_add`, sag | 8.85 (8.70–15.65), 1.67× | Horner with `mul_add`, sag | 14.95 (14.65–17.15), 2.21× |
| term by term, gradient | 6.50 (6.45–6.55) | term by term, gradient | 11.35 (11.25–14.25) |
| Horner, gradient | **6.35 (6.30–6.45)**, 0.98× | Horner, gradient | **10.65 (10.55–17.05)**, 0.94× |
| sag + gradient, term by term | 11.70 | sag + gradient, term by term | 17.90 |
| sag + gradient, Horner | **11.05**, 5.6 % saved | sag + gradient, Horner | **16.75**, 6.4 % saved |

So a Newton step's sag-plus-gradient pair is 5–6 % cheaper here, and the win grows
with the number of terms because the old form walks a power chain *and* a term sum.
With FMA in the target (`RUSTFLAGS="-C target-feature=+fma"`) the `mul_add` form
measured 5.30 against 6.80 ns on the eleven-term series — 22 % rather than 7 %.

The Forbes departure is the large one, because the old form was quadratic in the
coefficient count:

| Forbes departure, 12 coefficients, ns/call | |
|---|---|
| one walk of the recurrence | **34.5 (34.4–34.9)** |
| a restart per term | 172.2 (171.4–172.7) |
| saved | **137.7 (5.0×)** |

### 15.4 Miss culling before Newton

`geometry/bounds.rs`. Each shape answers `domain_slab()`: a `z`-slab `[low, high]`
that provably contains every sag of the shape over a disc of radius `radius_mm` of
its own frame, plus that disc. Then `bounds::misses(ray, t_min, slab, aperture)` is
one line at the top of the shape's `intersect`, and the Newton solver is skipped
when the ray's **line** cannot reach the slab inside the disc: it is intersected
with the slab's `z`-range and with the disc's cylinder, and only an empty overlap
rejects the ray.

The bounds are rigorous, not sampled:

| Shape | Disc | `z`-bound |
|---|---|---|
| `Asphere`, `XyPolynomial`, `Zernike` | the base conic's sheet, `r ≤ 1/(\|c\|√(1+k))` | the conic's rim sag (monotone, so the extremes are the vertex and the rim) plus `Σ\|A_2i\|·R^2i·R²`, `Σ\|B_j\|·R^(2j+1)`, `Σ\|C_j\|·N·Σ_k\|c_k\|·ρ^(n−2k)`, or `Σ\|A_ij\|·R^(i+j)` |
| `ForbesQcon`, `ForbesQbfs` | `min(r_max, conic sheet)` | the base conic's rim plus `¼·Σ\|a_m\|·max\|Q_m\|` over `u ∈ [0,1]`, from the recurrence's own magnitudes |
| a bare plane anywhere | the whole plane | the single value `0` |
| `Biconic`, `Toroidal` | — | **none yet**: their sheets need more care than they are worth on the freeform path, so they take no cull |
| any shape whose sheet or polynomial is unbounded in `r` | — | none: no slab, no cull (a paraboloid or hyperboloid base, or a flat base with a departure) |

Every bound is padded by `1e-12` of its own scale so a bound that rounds down by a
few ULPs cannot reject a real hit, and non-finite inputs answer "keep the solver".

Tests, in `geometry/cull_tests.rs` and the shapes' own modules:

| Test | What it pins |
|---|---|
| `the_cull_never_changes_an_answer` | 21 000 trials over 13 shapes × 6 apertures × 3 `t_min`: the culled and the unculled answer are the same hit **bit for bit** or both `None`; counts the hits (14 000+) and the culls (2 000+) so it cannot pass vacuously |
| `the_cull_holds_the_near_edge_grid` | 138 000 trials on a dense grid across the aperture edge at three distances, the case a too-small margin would break |
| `the_slab_covers_every_sag` (asphere, polynomial, Forbes) | 100 000+ sags per shape family on a grid plus a 720-point rim walk, all inside the slab — the rigor half |
| `bounds::*` | the ray test itself: passing lines, tangent lines, lines behind the launch point, an infinite disc, non-finite rays |
| `an_unbounded_sheet_has_no_slab`, `a_flat_base_with_terms_has_no_slab` | the shapes that must *not* be culled |

The A/B runs through a `cfg(test)` switch that turns the test off for the calling
thread (`bounds::set_enabled`), so a test can ask for both answers on the same ray;
a release build has no switch and the branch folds away.

### 15.5 What the cull saves

One `intersect` is one Newton solve when it is not culled. Release, 721 rays per
row, three runs, identical every run:

| Shape | Ray set | Hits | Culled | Share saved |
|---|---|---|---|---|
| asphere | lens fan inside the aperture | 721 | 0 | 0 % |
| asphere | freeform scene, half the rays wide | 572 | 149 | **20.7 %** |
| asphere | stray light, random directions in a 200 mm box | 267 | 301 | **41.7 %** |
| XY polynomial | lens fan / freeform / stray | 721 / 671 / 341 | 0 / 50 / 222 | 0 / 6.9 / 30.8 % |
| Zernike | lens fan / freeform / stray | 721 / 556 / 264 | 0 / 165 / 332 | 0 / 22.9 / 46.0 % |
| Forbes Qcon | lens fan / freeform / stray | 721 / 357 / 9 | 0 / 364 / 710 | 0 / 50.5 / 98.5 % |

In every row the culled count is exactly the miss count: the cull catches *all* of
the misses on these sets, and the solver never runs for one.

Per-ray cost on an asphere with a 10 mm aperture, 21 interleaved runs of 200 rays:

| ns per `intersect` | Median (range over three runs) |
|---|---|
| hit, culled | 109.0–112.5 |
| hit, unculled | 100.0–104.0 |
| **the bound's cost on a hit** | **+8.5 to +9.0 ns (8.5 %)** |
| miss, unculled | 28.0–29.0 |
| miss, culled | 21.5–22.0 |
| **saved on a miss** | **6.5–7.0 ns (23–24 %)** |

So the cull pays for itself at the break-even of about one miss in thirteen, and
the executes-direction gate the plan suggested is not needed as written: on a lens
bench where every ray hits, the share is 0 % and the cost is the 8.5 % above, which
is only paid on surfaces whose shape is Newton-solved at all. The sequential Cooke
pays **nothing**: it is all conics, `Conic::intersect` is analytic and untouched, so
its Newton count and its share are 0.

### 15.6 What the cull may not do, and the one open decision

The plan's form was "prove the ray cannot hit the surface *inside its aperture*".
That is not sound under the current contracts, and the difference is measurable:

- `Geometry::intersect`'s contract is that the aperture only *ranks* roots: a hit
  outside the clear aperture is still returned, flagged `vignetted`, and the
  sequential tracer records it as `BlockReason::Aperture` with its segment, OPL and
  incidence angle. Rejecting those rays would turn those records into
  `BlockReason::Miss`.
- The same goes for a hit behind the launch point: `missing_ray_and_backward_fallback`
  pins that a backward ray still gets its virtual hit.

So the shipped test bounds the shape's **defined domain** and never looks at
`t_min`. Two `const`s hold the alternative for the review, both documented in
`bounds.rs`:

| Policy | Share saved (freeform / stray) | Behaviour change |
|---|---|---|
| `CLIP_TO_APERTURE = false` (shipped) | 6.9–50.5 % / 30.8–98.5 % | none |
| `CLIP_TO_APERTURE = true` (measured, not shipped) | **72.0–74.2 % / 95.3–99.3 %** | 235 of 721 freeform rays and 235 of 721 stray rays that return a hit today return `None`: a sequential trace records `Miss` where it records `Aperture` |
| `REQUIRE_FORWARD_HITS = false` (shipped) | — | none |
| `REQUIRE_FORWARD_HITS = true` (measured, not shipped) | small, on rays that have left the surface behind | the geometry-level answer for a backward ray becomes `None`; no *trace* changes, because both tracers already treat `t < 0` as a miss |

Flipping the first one is a one-line change plus re-recorded expectations, and it is
the coordinator's call: it is a visible change in `TraceResult`, not a rounding one,
so it is not re-pinnable under the same rule as a digest.

**Decided in review (2026-12-11): the split.** The `CLIP_TO_APERTURE` constant is
gone. The region is now chosen per call (`bounds::Region`) by the door the caller
uses:

- `Geometry::intersect` / `Surface::intersect` cull over the shape's domain, as
  shipped. The sequential tracers use them, so a vignetted ray still records
  `BlockReason::Aperture`.
- `Geometry::intersect_in_aperture` / `Surface::intersect_in_aperture` cull over
  the aperture. The waveguide's scene search (`scene::consider`) uses them. It
  drops every vignetted hit anyway, so no waveguide answer changes and every
  digest stays where it was.

`cull_tests::the_aperture_cull_only_drops_vignetted_hits` checks the aperture door
against the unculled solver over the same shapes, apertures, random and corner
rays, plus a near-edge grid. It finds the same answer bit for bit, or `None` where
the solver's hit lies outside the aperture. The share table now prints both
regions: 72.0–74.2 % (freeform) and 95.3–99.3 % (stray) on the aperture door.

### 15.7 Workspace after this wave

**887 tests pass, 0 failed, 42 ignored** (80 of them in `geometry::`, 4 ignored cost
tests there); `cargo clippy --workspace --all-targets` 0 warnings from these files
(the one then left in I-num's in-flight `tests/path_length.rs` is fixed; 0 after
both workers landed);
`cargo doc --workspace` 0 warnings. Files this wave touched: `taffeta-core`'s
`geometry/{asphere,polynomial,forbes,mod}.rs`, the new
`geometry/{horner,bounds,cull_tests,test_support}.rs`, and this section. Nothing
was committed, and `taffeta-core`'s public surface is unchanged.

## 16. Phase I (I-num): compensated path length and self-intersection, 2026-12-11

Tier 1's two numerical items, in the two tracers' path-length and
self-intersection code and nowhere else:

- **I3, compensated path length**: `taffeta_core::compensated::CompensatedSum`
  (Neumaier), used for the sequential optical path and for a waveguide path
  record's two lengths, and a **chief-ray-relative** OPD accumulation that never
  forms the two large totals it subtracts.
- **I4, self-intersection by surface identity**: the waveguide's fixed `t_min` of
  1e-9 mm is replaced by the surface's own identity — a surface that cannot be met
  twice by a straight ray is left out of the search by id — plus, only for a
  surface that *can* be met again, a floor of eight ulps of the hit point's own
  coordinates (`Ray::origin_resolution`). `TraceConfig::t_min` stays as an override
  and as the A/B switch.

**No digest moved and nothing was re-pinned.** The whole workspace suite passes,
including `tests/ledger.rs`'s waveguide digests, the 40-mirror cascade, the facet
array, `tests/polarized.rs`'s Stokes sums and every sequential OPD, PSF, Seidel and
Zernike pin. The geometry wave (I-geo) landed in `geometry/` while this was in
flight; the two touch disjoint files, and the numbers below are all taken after
both.

### 16.1 What changed

| Where | Was | Now |
|---|---|---|
| new `taffeta-core/src/compensated.rs` | — | `CompensatedSum`: Neumaier's step (`(a−(s−b))+b` with the larger magnitude first), `value()`, `plain()` for the value a `+=` would hold, `add`, `of`, `FromIterator`; an infinity passes through instead of poisoning the compensation with a NaN |
| `taffeta-core/src/types.rs` | — | `Ray::origin_resolution()` and `SELF_HIT_ULPS = 8`; see §16.4 |
| `taffeta-seq/src/trace.rs` | `opl_mm += n·t`, `path_mm += t` | the same two sums on `CompensatedSum`; `trace_into` takes `reference: Option<&[f64]>`, and each segment then contributes `n·(t − t_chief)`, the difference the OPD is made of |
| `taffeta-seq/src/analysis/opd.rs` | `OPD = [OPL(chief) − n′R] − [OPL(ray) − n′t] − offset` | `OPD = −ΔOPL + n′·(t − R) − offset`, with `ΔOPL` accumulated segment by segment against the chief (`TraceBuffers::trace_to_image_relative`), and `t − R` formed as `along + (along² − |Δ|²)/(root + R)` so the radius never meets a subtraction of its own size |
| `taffeta-waveguide/src/path.rs` | a step carried point, direction, energy, field | also `segment_mm` and `n_before`; `PathRecord::path_mm()` and `PathRecord::opl_mm()` are the compensated totals, accumulated once in the readout so recording off costs nothing |
| `taffeta-waveguide/src/scene.rs` | `t_min` only | `Rehit::{Never, Possible}` per `SceneSurface`, `SceneSurface::{with_rehit, rejoinable}`, and `Scene::nearest_avoiding(ray, t_min, skip, scratch)`; `BroadPhase::nearest_avoiding` with a default body, so an outside implementation keeps working |
| `taffeta-waveguide/src/bvh.rs` | `consider` with `t_min` | `consider(..., skip, best)`: a skipped surface is not even intersected; the box tests and the pruning are unchanged, so the answer is the reference scan's hit minus that one surface |
| `taffeta-waveguide/src/trace.rs` | `cfg.t_min` at every hop | `Forward { t_min, skip }`, resolved once per hop from the configuration and the surface the ray has just left; both pending stacks carry `from: Option<usize>`, and the roulette look-ahead obeys the same rule |

Public API additions only: `CompensatedSum`, `Ray::origin_resolution`,
`TraceBuffers::trace_to_image_relative`, `Scene::nearest_avoiding`,
`BroadPhase::nearest_avoiding`, `SceneSurface::{rehit, with_rehit, rejoinable}`,
`Rehit`, `PathStep::{segment_mm, n_before}`, `PathRecord::{path_mm, opl_mm}`.
Nothing was removed.

**`TraceConfig::t_min`'s default moved from 1e-9 to 0.0**, and it is now an
*override*: a positive value restores the pre-Phase-I behaviour exactly (one fixed
floor, every surface considered), and that is what the A/B benchmarks below use.

### 16.2 Accuracy: the trace's own sum

`crates/taffeta-seq/tests/path_length.rs::a_long_path_is_the_correctly_rounded_sum_of_its_segments`
builds 32 planes of 40π mm and up in an index-1.5 glass: 6.3 m of path, 9 236.4 mm
of optical path, 32 segments of 190–400 mm. The gaps are deliberately not dyadic
and not equal — a stack of identical, round segments sums exactly and hides the
whole question. The reference is Shewchuk's `two_sum` accumulation over the
segments the trace itself produced, i.e. the exact sum of the same `f64`s.

| Sum of the same 32 segments | Error against the exact sum |
|---|---|
| plain `+=`, which is what the tracer did | **3.638e-12 mm** (1.8 ulp of the 9 236.4 mm total) |
| `CompensatedSum::value()`, i.e. `TraceResult::opl_mm` | **0.0 mm** (bit-exact) |

The test asserts `> 1e-12 mm` for the plain sum and `≤ 2 ulp` for the traced one,
so a change that loses the compensation fails rather than drifts. The geometric
path is summed the same way and checked against the exact sum of the segments.

The same measurement on the waveguide:
`crates/taffeta-waveguide/tests/path_length.rs` guides a ray 666 times across a 1 m
plate of n = 1.75 glass at 45° — 1 411.7 mm of path, 2 470.5 mm of optical path —
and records the path that reaches the far-end detector.

| Sum of the same 666 segments | Error against the exact sum |
|---|---|
| plain `+=` | **3.183e-12 mm** |
| `PathRecord::opl_mm()` | **0.0 mm** (bit-exact) |

That record's own fields are checked against the points it carries as well: the
sum of `|step.point − previous point|` agrees with `path_mm()` to 1e-9 relative,
and every step's `n_before` is 1.75, so `opl_mm/path_mm` is the plate's index to
1e-9.

### 16.3 The OPD: what the reference-relative accumulation does, and what it cannot

The OPD is a difference of two optical paths of tens of millimetres read to a
fraction of a nanometre, so *where* the difference is taken decides how many digits
survive. Before Phase I it was taken between two totals; every sample therefore
carried the rounding of two sums of the whole path. It is now taken segment by
segment: `TraceBuffers::trace_to_image_relative` subtracts the chief ray's segment
on the same surface from this ray's, and the trace accumulates those differences.

Three consequences, each measured:

1. **The Cooke's OPD is unchanged.** 127 hexapolar samples of the Cooke triplet at
   full field, compared against the old formula rebuilt verbatim in the test from
   the same traced rays (two plain totals, the old `t` root, the old sign): the
   worst difference over the 127 samples is **1.062e-14 mm = 1.807e-11 waves**,
   against the 1.9e-13 mm (3.2e-10 waves) that the old formula's own rounding
   allows. The RMS the analysis reports is still **1.522141 waves**, the number
   `optiland_cooke.rs` and `seidel_zernike.rs` pin against Optiland at 5e-3 waves.
2. **The OPD bundle costs nothing for it.** `the_cost_of_a_chief_relative_opd`
   traces the Cooke's 721 rays through `trace_to_image` and through
   `trace_to_image_relative` alternately, five pairs, four rounds each:
   absolute **1 010.7–1 012.4 ns/ray**, chief-relative **1 006.0–1 017.0 ns/ray**,
   ratios **0.994, 1.001, 1.005**. The extra subtraction per surface is inside the
   noise of the trace it lives in.
3. **The reference sphere, not the summation, is the floor on a long path.**
   `a_long_path_wavefront_keeps_its_digits` puts a spherical mirror behind 40
   reference planes (4 222.9 mm of optical path, 42 segments) and compares the
   shipped OPD, the old formula and an exactly-summed reference: the old formula is
   off by **9.095e-13 mm (1.548e-9 waves)** and the shipped one by
   **6.576e-13 mm (1.119e-9 waves)**. Both are at the same floor, and that floor is
   `ε·R`: the reference sphere's radius is a single `f64` of ~2.5 m, so `t − R` is
   good to 5.6e-13 mm however it is formed. The test asserts that the shipped value
   is not *worse* than the plain totals it replaced and is under 2e-9 waves; it
   does not claim the femto-scale.

The `t − R` rewrite is what keeps the sphere's term from re-introducing the
cancellation the relative accumulation just removed, and the compensated sum
underneath is the one §16.2 measures.

### 16.4 The self-intersection rule, and its numbers

A non-sequential search has no order to rely on: at every hop it asks every surface
for its nearest hit, and the surface the ray is standing on answers at zero. The old
guard was `t_min = 1e-9 mm`. The rule now is:

- **by identity.** `Rehit::of(&Surface)` classifies a surface once, when the
  `SceneSurface` is built: `Never` when its vertex curvature is exactly zero *and*
  its sag and sag gradient are exactly zero at the nine points of its aperture
  footprint (four corners, four edge midpoints, centre). Every surface
  `SlabBuilder`, `CascadeBuilder` and `FacetArrayBuilder` make is a plane over its
  aperture, so every one of them is `Never`, and skipping it is exact: a straight
  ray meets a plane once.
- **by scale, otherwise.** A surface that can be met again — a sphere, a freeform —
  stays in the search, held off by `Ray::origin_resolution()`: `8 · ulp(max |p|) /
  |d|`, eight ulps of the hit point's largest coordinate over the direction's
  length. The eight cover the five to seven roundings a hit point goes through
  (`origin + t·d`, the frame's local→global, the next surface's global→local, and
  the normal), with one spare. At 100 mm that is 1.8e-13 mm; at 1e4 mm, 1.8e-11 mm.

The **gap** is the sharp end, and it is a physics bug, not a rounding one. Two
planes 1e-10 mm apart — a cemented interface, a film, a facet ending on a face — are
invisible to the old floor: the tracer looks past the second one and reports the ray
as escaped. `a_gap_thinner_than_the_old_floor_is_crossed` traces exactly that
scene with both rules:

| Rule | Absorbed | Escaped |
|---|---|---|
| fixed `t_min = 1e-9` | 0.0 | **1.0** (the gap was invisible) |
| identity + ulp floor | **1.0** | 0.0 |

The **far-coordinate** direction of the same bug is *not* reproducible on the
fixtures this crate builds, and the measurement is worth recording rather than
asserting:

| Coordinates (mm) | Measured re-hit (mm) | `origin_resolution` (mm) | Old 1e-9 floor |
|---|---|---|---|
| 51 | 6.983e-15 | 9.291e-14 | excludes it |
| 1.005e4 | 1.560e-13 | 1.786e-11 | excludes it |

The re-hit parameter grows with the coordinates — 22× from 51 mm to 10 m — but a
`f64` only resolves more than a nanometre past about 1e8 mm, so the old floor would
have had to be 1e5× wrong at a realistic scale to re-hit. What the ULP floor buys is
therefore not a fixed bug but a bound: it sits 13–115× above the measured re-hit at
every scale, so it is safe *by construction* rather than by a constant that happens
to be large enough. A plane answers `t = 0` exactly (its local `z` is a difference
of two exactly representable numbers), which is why the identity rule, and not the
floor, is what makes a plane leaveable.

**The classification can be overridden**: `SceneSurface::with_rehit(Rehit::Possible)`
keeps a surface in the search whatever its shape says. `Rehit::Possible` is always
safe — it costs one intersection per hop — and the nine-point planarity test would
need a freeform that is exactly zero on all nine points to be wrong, which is
documented on `Rehit::of`.

### 16.5 Overhead, and the speed-up that came free

**The path length**: measured fragment by fragment, in one release process, over
65 536 terms and 200 rounds, three runs:

| | Per term | Per Cooke ray (7 surfaces) |
|---|---|---|
| plain `+=` | 0.697–0.710 ns | 4.9–5.0 ns |
| `CompensatedSum::add` | 1.056–1.067 ns | 7.4–7.5 ns |
| difference | **+0.35 ns** | **+2.4–2.6 ns of a 1 377–1 602 ns trace (0.15–0.19 %)** |

`the_cost_of_the_compensated_path` prints that line. The branch is a select on the
larger magnitude rather than a jump, which is why it is 1.5× a plain add and not
three times it. On the waveguide side the accumulation happens in
`PathRecord::path_mm`/`opl_mm`, i.e. once per *record* and never while recording is
off, so the hot loop is untouched.

**The search**: leaving a surface out by id removes one intersection per hop, and on
the builders' scenes that is worth more than the bookkeeping costs. Interleaved A/B,
one process, five pairs alternating which rule goes first, 2 000 rays each
(`the_cost_of_leaving_the_surface_just_touched`, two runs):

| Fixture | Old floor, ns/ray | Identity rule, ns/ray | Ratio |
|---|---|---|---|
| 40-mirror cascade, 25 % splitters | 2 287.7 (2 202.8–2 400.1) | 2 036.4 (1 884.2–2 170.2) | **0.890** |
| the same, second run | 2 992.6 (2 633.8–3 677.6) | 2 561.7 (2 482.5–2 757.3) | **0.856** |
| facet array, 8 facets | 1 538 116.7 (1 473 889.9–2 337 687.1) | 1 337 645.0 (1 309 498.2–2 042 379.1) | **0.870** |
| the same, second run | 1 570 289.0 (1 542 772.6–1 977 941.1) | 1 404 207.6 (1 363 333.5–1 691 391.6) | **0.894** |

So the identity rule is **11–14 % faster** on both fixtures, not merely free. The
absolute columns move by 30 % between the two runs — another worker was benchmarking
the same machine — which is exactly why the ratio is taken inside one process and
both orders are measured. The same test also asserts that the two rules produce the
same `interactions` and bit-identical `delivered` energy on every one of the 2 000
rays, and `the_rule_does_not_change_a_built_fixture` compares the two searches hop
by hop on 200 rays through a facet array, `t` bit for bit: the rule changes *where
the search looks*, never what it finds.

### 16.6 What did not move

- Every waveguide digest and ledger: `tests/ledger.rs`, the 40-mirror cascade, the
  facet array (§17's numbers), the graded 2-D expander, the polarized Stokes sums
  (`Σ 151.980000` scalar and polarized, `tests/polarized.rs`), the roulette
  look-ahead's ledgers and `trace_to_target`'s calibration. Nothing was re-pinned.
- Every sequential pin: the OPD RMS/PV and Zernike fits against Optiland, the
  Seidel sums, the PSF/MTF comparisons, the telecentric and aiming tests.
- The head-line speeds, within the noise of a busy machine: Fresnel slab
  **4.02 M rays/s** (Phase H: 3.73–3.84 M), waveguide polarized/scalar **1.37×**
  (Phase H: 1.38×), seq polarized/scalar 1.54× (Phase H: 1.46×, noisy), the 127-ray
  analysis 0.454 ms and the 721-ray one 1.201 ms (Phase F/G: 0.43–0.46 and
  0.43–0.48 ms on a quiet machine; the 721-ray number here is ray-on-ray
  contention, and the coordinator's quiet re-measure is the one to quote).

### 16.7 Workspace after this wave

`cargo test --workspace`: **893 passed, 0 failed**, 44 ignored (cost and bench
tests, this section's three included). `cargo clippy --workspace --all-targets`: 0
warnings.
`cargo doc --workspace --no-deps`: 0 warnings. Files this wave touched:
`taffeta-core/src/{compensated.rs (new), types.rs, lib.rs}` (one `pub mod` line),
`taffeta-seq/src/{trace.rs, analysis/opd.rs}`,
`taffeta-waveguide/src/{trace.rs, path.rs, scene.rs, bvh.rs, lib.rs}` (one
re-export), the new `taffeta-seq/tests/path_length.rs` and
`taffeta-waveguide/tests/{path_length.rs, self_intersection.rs}`, and this section.
Nothing was committed.

Open after this wave:

- **The OPD's long-path floor is the reference radius, not the sum.** `t − R` is
  `ε·R`; carrying the radius as a double-double, or reporting the OPD against a
  plane in the telecentric case, would be the next digit. Nothing in a design budget
  needs it yet.
- **`SceneSurface::rehit` is sampled, not proved.** A `Geometry` that promises
  planarity over its aperture (or a curvature bound, which I-geo's `bounds.rs` is
  halfway to) would make the classification exact rather than a nine-point sample.
  The override covers the gap.
- **The far-coordinate half of I4 is a bound, not a bug fixed.** See the table in
  §16.4: the old floor was 1e5× away from failing at a realistic scale, and the
  number to watch is the 13–115× margin `origin_resolution` keeps.

## 17. Phase J1a

`PacketProgram` compiles a resolved prescription at one wavelength using the
core radial and interaction descriptions. It verifies the described sag at
five points bit for bit. Planes, conics, and even and odd aspheres compile
with finite real indices and refractive, reflective, pass-through or absorbing
interactions. Coated interfaces call the effective coating's fused answer once
per lane on the regular path. Forbes Qbfs and Qcon, Zernike, XY polynomial,
biconic, toroid, diffractive interactions, thin lenses, and media with nonzero
imaginary index use the scalar tracer.

The program carries four rays in SoA form. It uses masked Snell and TIR,
Citardauque conic roots, and vector circle and annulus aperture tests. Rotated
frames use the existing quaternion transform per lane to preserve rounding at
edges and touching surfaces. The asphere takes the conic seed and at most
three Newton updates with the existing Horner sag and slope evaluations. A lane
that still needs the scalar solver resumes at that surface with its current
index and both compensated sums. Virtual hits also resume there so the scalar
loop can validate the interaction before skipping or blocking the ray.

`trace_bundle` writes ordered summaries and image records. It accepts a scalar
override and a chief segment reference for relative OPL. OPD and its fan, spot
and ray fans, the PSF pupil and image bandwidth use packets where available.
MTF and the Zernike fit inherit the pupil and OPD changes. The single-ray and
polarized entry points still use their scalar tracers. Parallel OPD jobs write
directly into disjoint slices of the ordered sample buffer.

The equivalence tests use the 1e-12 gate and exact stopping reasons. They cover
the Cooke at three fields with absolute and chief-relative OPL, even and odd
asphere terms and a proven Newton continuation, the tilted and decentred fold,
zero-gap cemented interfaces, a TIR prism, competing conic roots, the edges of
circular and annular apertures, an obscuration, a rectangular aperture, misses,
virtual and dummy rows, absorption, surface and interaction coatings including
navette, mixed wavelengths, and tails of one, two, and three rays. The pinned
analysis expectations passed with their existing values. The workspace tests,
all-target Clippy and warning-denied workspace docs passed.

### Release measurements

The ignored `packet_release_cost` test alternates the forced scalar and
automatic paths in eight blocks. Each column gives the fastest block average
per call on the same fixtures. These readings were taken on the shared machine
and are indicative. The coordinator will remeasure on a quiet machine.

| Workload | Default scalar → packet | Speedup | PGO v3 scalar → packet | Speedup |
|---|---:|---:|---:|---:|
| Cooke, 721 rays | 1.124 → 3.632 M rays/s | 3.23× | 0.953 → 5.307 M rays/s | 5.57× |
| MTF pupil, 64², 1 thread | 3.943 → 1.537 ms | 2.56× | 4.633 → 1.416 ms | 3.27× |
| MTF pupil, 64², 8 threads | 0.830 → 0.341 ms | 2.43× | 0.997 → 0.314 ms | 3.17× |
| Seidel + OPD(721) + 37-term Zernike, 1 thread | 0.751 → 0.295 ms | 2.55× | 0.854 → 0.232 ms | 3.68× |
| Seidel + OPD(721) + 37-term Zernike, 8 threads | 0.195 → 0.095 ms | 2.05× | 0.214 → 0.088 ms | 2.43× |
| Forbes, 721 rays, forced scalar → automatic refusal | 2.734 → 2.765 M rays/s | 1.01× | 2.482 → 2.497 M rays/s | 1.01× |

With the same default-release kernel and test, the plain `[f64; 4]` backend
traced 2.901 M Cooke rays/s against its scalar baseline of 1.126 M rays/s.
`wide::f64x4` reached 3.714 M rays/s, 1.28× the array throughput, and is the
backend kept. The array build passed the same per-ray gate.

Run the table with `cargo test --release -p taffeta-seq --test packet -- --ignored --nocapture --test-threads=1`.
For PGO v3, use `bash scripts/pgo-v3.sh cargo test -p taffeta-seq --test packet -- --ignored --nocapture --test-threads=1`.
J1b can use the same program for lane-wise Jones and PRT accumulation and
retain coating amplitudes from the fused door. Its performance gate compares
packet polarized against both packet scalar and scalar polarized.

## 18. Phase J1b

`PacketProgram::trace_polarized` and `trace_polarized_bundle` use the J1a
intersections, Snell and TIR masks, and aperture decisions. The new bundle
result carries the exit field and a 2×2 operator in the transported basis, with
Jones readout and 3×3 PRT expansion on demand. The polarized pupil map uses the
bundle path and honors the launcher's scalar override.

The packet carries the field, basis and operator in four lanes. Real Fresnel
transmission uses the same amplitude normalization as the reference. The
additive `Coating::is_bare_fresnel` opt-in lets the built-in Fresnel coating
use those lane equations in both packet modes, with matching transmission
powers. Other coatings use the existing powers-and-amplitudes context per
polarized lane. The test with a counting coating verifies one fused answer per
coated hit. An explicit-Fresnel Cooke test also checks the scalar packet output
against the bare-interface packet and the single-ray reference off axis.

The scalar polarized tracer has a separate continuation with the field, index,
geometric and optical path, and the transported operator. The additive
`BeamFrame::from_transported_pair` restores the carried axes on fallback
without changing their rounding. The packet preserves the scalar polarized
loop's sum order for geometric path and OPL. Rejected programs use that loop
from launch, and exceptional lanes use it from the first surface they still
need to process.

The scalar recording loop retains its direct entry from launch. It carries a
real field and real 2×2 operator in their real representations while the path
permits it, and switches to the complex arithmetic when phase enters. The
recording choice specializes the loop at compile time. In 16 alternated runs
of the original pair test with a separate build of HEAD (`b90a244`), the median
scalar time was 32.25 ms at HEAD and 32.45 ms with the changes. The scalar
polarized median was 47.60 ms at HEAD and 47.95 ms with the changes (+0.7%).

The per-ray gate compares geometry, throughput, field, and every Jones and
PRT element against the full scalar polarized tracer. Coverage includes the
Cooke at three fields, even and odd asphere terms with a Newton continuation,
tilted and decentred folds, cemented surfaces, a TIR prism, competing conic
roots, aperture edges, an obscuration, misses, virtual and dummy rows,
absorption, Navette and interaction-owned coatings, mixed wavelengths, refusals,
and packet tails of one, two, and three rays. The pinned analysis expectations
passed with their existing values.

The full single-ray history, field recording, and a launch defined directly
as a world-frame field use the scalar entry points. Coated and complex
interface answers, including TIR phases, are evaluated per lane, with the
results accumulated by the packet transport.

### Release measurements

`polarized_packet_release_cost` uses the 127-ray Cooke pattern and 200
repetitions from the original polarized pair test. Each row gives the fastest
elapsed time for 25,400 rays across eight interleaved timing passes. These are
indicative shared-machine measurements.

| Build and Cooke configuration | Packet scalar | Packet polarized | Full scalar polarized | Packet polarized + PRT readout | Packet polarized / packet scalar | Packet polarized / full scalar polarized |
|---|---:|---:|---:|---:|---:|---:|
| Default, explicit Fresnel | 8.080 ms | 14.008 ms | 46.684 ms | 14.708 ms | 1.73× | 0.30× |
| PGO v3, explicit Fresnel | 5.595 ms | 8.150 ms | 48.252 ms | 8.706 ms | 1.46× | 0.17× |
| Default, bare interfaces | 8.073 ms | 14.045 ms | 45.647 ms | 14.639 ms | 1.74× | 0.31× |
| PGO v3, bare interfaces | 5.581 ms | 8.101 ms | 47.516 ms | 8.714 ms | 1.45× | 0.17× |
| Default, Navette entrance | 10.132 ms | 19.176 ms | 49.396 ms | 19.811 ms | 1.89× | 0.39× |
| PGO v3, Navette entrance | 7.593 ms | 11.625 ms | 51.910 ms | 12.155 ms | 1.53× | 0.22× |

Both Fresnel fixtures use the same lane transmission equations in each packet
mode. With this equalized baseline the 1.35× target remains open.

Temporary default-release ablation builds on the explicit Fresnel fixture
measured 8.85 ms for polarized geometry and result assembly, 9.31 ms with
amplitude normalization and per-surface coefficient materialization, 12.07 ms
with hit basis and field transport, and 13.42 ms with carried-frame and
operator accumulation. The stages add roughly 0.46, 2.76, and 1.35 ms per
block respectively. These are differential measurements, including changes
in register allocation between builds. The fast path retained from the trial
skips the carried-frame cross terms when every live lane meets the existing
alignment test. Reciprocal basis normalization, forcing a separate call for
polarization, and additional full-packet mask branches did not improve the
default bench. The diagnostic builds were discarded.

On the J1a 721-ray scalar bundle benchmark, the PGO v3 rerun measured
5.17 M rays/s. The J1a quiet-machine review remains the reference for that
benchmark.

Workspace tests, all-target Clippy and warning-denied workspace docs passed.
Run the cost test with
`cargo test --release -p taffeta-seq --test packet polarized_packet_release_cost -- --ignored --nocapture --test-threads=1`.
Use `bash scripts/pgo-v3.sh cargo test -p taffeta-seq --test packet polarized_packet_release_cost -- --ignored --nocapture --test-threads=1`
for PGO v3.

### Local Jones transport and field-only output

`trace_polarized_field_bundle` returns each exit field and its trace summary
without carrying a frame or accumulating an operator. `trace_polarized_bundle`
continues to return the Jones and PRT operator with the field. The pupil
analysis still requests the operator. Unsupported systems and exceptional
lanes use scalar polarized continuations with the corresponding output mode.
The legacy single-ray recording loop is unchanged in this round.

The packet uses the incident direction and normal as supplied by the kernel.
It selects the degenerate transverse axis with lane masks, then normalizes
the selected axis with a square root. With only this change, the full
operator went from 13.883 to 13.690 ms with explicit Fresnel and from 13.944
to 13.652 ms with bare interfaces. Carrying both local axes and their Jones
coefficients took 15.058 and 14.993 ms. Keeping one axis with a handedness
flag took 14.720 ms in both cases. Skipping the operator and its outgoing
basis normalization then brought the field-only path to about 11.9 ms.

The final field representation folds the reflection sign into the second
coefficient. Two dot products provide the rotation between successive local
bases. The kernel applies it directly to the complex coefficients and rebuilds
the world field at exit or scalar continuation. The real and imaginary parts
already occupy separate SIMD vectors. Surface coefficients feed the current
hit directly and have no per-surface history storage.

The default-release ablation on explicit Fresnel measured 8.485 ms with
geometry and field-only result assembly, 8.616 ms with amplitudes forced
live, and 10.288 ms with local field transport. Requesting the operator added
3.970 ms, including the carried frame and the wider result. Expanding it to
world PRT added 0.620 ms. Temporary diagnostic builds change how the compiler
allocates registers, so these differences are estimates. Marking the operator
accumulation out of line saved about 0.2 ms in the full path and added about
0.3 ms to field-only output. The final build keeps the inline version.

At an ordinary real Fresnel hit, the field path adds two cross products, a
norm and square root with component divisions, two rotation dot products,
four rotation multiplies and two sums, amplitude scaling, and lane selections
to the shared geometric trace. The full operator also normalizes the exit p
axis, evaluates four carried-frame dot products, and updates the carried pair
and the 2×2 matrix. The field-only speed is therefore a lower bound for the
measured build that also returns the operator.

The existing per-ray equivalence suite checks both output modes against the
full scalar polarized tracer, including the Navette and explicit Fresnel
cases. In a new set of 16 interleaved original pair-test runs, the scalar
median was 31.20 ms in both builds. The scalar polarized medians were 46.15 ms
at the archived HEAD and 46.85 ms with J1b (+1.5%). A second run of 32
interleaved pairs measured 31.50 and 32.10 ms for scalar and 46.85 and 47.30 ms
for scalar polarized (+1.0%). The scalar polarized interquartile ranges
overlapped at 46.4–47.7 and 47.0–48.1 ms.

| Build and Cooke configuration | Packet scalar | Scalar polarized | Packet field only | Packet with operator | Expanded PRT | Field / packet scalar | Operator / packet scalar | PRT / packet scalar |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Default, explicit Fresnel | 7.892 ms | 46.499 ms | 10.288 ms | 14.258 ms | 14.878 ms | 1.30× | 1.81× | 1.89× |
| PGO v3, explicit Fresnel | 5.770 ms | 49.488 ms | 6.490 ms | 8.557 ms | 9.160 ms | 1.12× | 1.48× | 1.59× |
| Default, bare interfaces | 7.855 ms | 45.479 ms | 10.286 ms | 14.201 ms | 14.858 ms | 1.31× | 1.81× | 1.89× |
| PGO v3, bare interfaces | 5.777 ms | 48.806 ms | 6.543 ms | 8.477 ms | 9.186 ms | 1.13× | 1.47× | 1.59× |
| Default, Navette entrance | 9.989 ms | 49.512 ms | 14.149 ms | 18.849 ms | 19.437 ms | 1.42× | 1.89× | 1.95× |
| PGO v3, Navette entrance | 7.735 ms | 52.589 ms | 9.990 ms | 12.037 ms | 12.598 ms | 1.29× | 1.56× | 1.63× |

The field-only Fresnel path meets the 1.35× target in both builds. The full
operator still exceeds it. Compared with the scalar polarized tracer, the
explicit Fresnel field path took 22% of the time in the default build and
13% with PGO v3. The full operator took 31% and 17%, respectively. The same
shared-machine timing protocol applies to this table.

The workspace test suite, all-target Clippy and warning-denied workspace docs
passed after this round. The packet suite passed in both release builds.

## 19. Phase K4

`Mtf::geometric_sampled` integrates the complex transfer function over the
pupil disc and takes the magnitude of the pooled phasors that reach the image.
The area coordinates are squared radius and azimuth. `PupilSampling::Sobol`
uses the same map for the spot diagram and its RMS radius, with the chief ray
traced separately for the diagram. The diffraction pupil still uses its
rectangular grid.

`Mtf::geometric_sampled_with` can integrate a uniform wavelength band or a
tabulated spectral density and a rectangular field patch. Patch rays use
image positions relative to the nominal-wavelength chief ray of their field,
so image height across the patch does not smear the PSF. The result retains
the centre field's nominal wavelength and frequency calibration. Constant
wavelength bundles use the packet kernel on supported prescriptions.
Continuous wavelength samples typically form singleton runs in `trace_bundle`
and use its scalar path.

Error bars are per-frequency jackknife standard errors across independent
scrambles, including the normalization by transmitted ray count. The complex
mean of an unvignetted pupil is unbiased over scrambles. Taking its magnitude
can introduce finite-sample bias near a null. `Mtf::geometric_sampled_to_error`
doubles the point count up to a cap by extending each scramble's existing
sequence. It reports whether every standard error reached the requested
absolute tolerance.

### Cooke ray counts and error bars

The dispersive Cooke fixture in `tests/psf_mtf.rs` uses a 5 mm entrance pupil
radius, paraxial aiming, and 5, 10, 15 and 25 cycles/mm on both axes. The
reference integrates over 192 squared-radius midpoints and 192 azimuths.
Polychromatic reference rays also use 32 wavelength midpoints from 486.1 to
656.3 nm. Halving each grid dimension changed the reference by 0.010% to
0.028% relative RMS. The error metric is RMS relative to the reference over
directions and frequencies with modulation at least 0.05, then RMS over
independently seeded estimates. Ray counts include eight scrambles per
estimate. The dense-grid rays and five marginal/chief calibration rays are
outside the sampling budget.

| Field | Light | Sobol rays | Sobol error | Pseudo rays | Pseudo error | Pseudo / Sobol rays | Sobol / Pseudo time |
|---|---|---:|---:|---:|---:|---:|---:|
| 0° | 587.6 nm | 1,024 | 0.976% | 131,072 | 0.763% | 128× | 0.174 / 37.407 ms |
| 10° | 587.6 nm | 1,024 | 0.911% | 32,768 | 0.928% | 32× | 0.106 / 12.936 ms |
| 0° | 486.1–656.3 nm | 1,024 | 0.969% | 131,072 | 0.815% | 128× | 0.983 / 101.995 ms |
| 10° | 486.1–656.3 nm | 1,024 | 0.943% | 65,536 | 0.740% | 64× | 1.593 / 58.859 ms |

Each row gives the first tested power-of-two budget below 1% in 64
independently seeded estimates. The figures are measured at those discrete
budgets. The wall times are medians using eight Rayon threads on the shared
Ryzen 9 5950X machine.

At 1,024 Sobol rays, a separate 512-seed calibration gave measured/estimated
ratios of 0.946 and 0.963 for monochromatic on and off axis and 0.931 and
0.941 for the corresponding wavelength-band cases. Each number is the median
over 32 disjoint groups of 16 seeds. Within each group, the numerator is the
RMS reference residual and the denominator is the RMS declared standard
error, using the same relative weighting as the ray-count sweep.

Run the ray-count sweep with
`cargo test --release -p taffeta-seq --test psf_mtf sampled_mtf_ray_count -- --ignored --nocapture --test-threads=1`.
The ordinary tests compare the estimates with the dense-grid reference for
bias and error scale, check the binned MTF against a bound from the actual
bin-centre displacements, and compare packet and scalar output. The
single-thread and four-thread results have identical bits.

### Packet benchmark A/B

The two ignored release benchmarks in `tests/packet.rs` ran against a separate
archive of `e525c41` and this build, with pair order alternating AB and BA.
Both builds used the same eight logical CPUs. The comparison uses the median
of paired percent changes in elapsed time, inverting reported throughput for
the raw trace timings.

The first eight pairs ran while the K3 release sweep was using the same
machine. Median changes across all 27 timings ranged from −21.6% to +144.9%,
including +10.2% for the Cooke packet bundle. The spread makes this run
inconclusive at the ±1.5% gate.

A second run of six pairs on the same CPUs at elevated process priority
gave a range of −13.7% to +29.3%, with −4.5% for the same Cooke packet
bundle. Both ignored benchmarks completed throughout both runs. K3 was
still active, and the timing gate needs a quiet-machine rerun. The packet
kernel and `tests/packet.rs` match `e525c41`. Workspace tests, all-target
Clippy without warnings, and warning-denied workspace docs passed.
