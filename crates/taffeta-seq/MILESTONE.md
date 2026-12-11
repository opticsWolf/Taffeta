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
| `aiming.rs` | `AimingMode`, `AimOutcome`, `Launcher` (`launch`, `aim`, `trace`, pupil radius override, pupil position, tolerance, iteration cap) |
| `footprint.rs` | the clear-aperture solve: `FOOTPRINT_RING_SAMPLES`, `SemiDiameterSolve`, `SequentialSystem::solve_semi_diameters` |
| `analysis/mod.rs` | module map and re-exports |
| `analysis/sampling.rs` | `PupilPattern` (hexapolar, rectangular, cross), `FanAxis`, fan points |
| `analysis/spot.rs` | `SpotDiagram`, `SpotPoint`, `RayFan`, `FanPoint`, `statistics` (centroid, RMS, geometric radius) |
| `analysis/opd.rs` | `Wavefront`, `PupilSample`, `OpdFan`: OPD against the chief ray with a reference sphere at the exit pupil, wavefront RMS/PV |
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
| Cooke on-axis spot RMS at 587.6 nm + cross-check | `tests/spot.rs` | **0.010743470 mm**, geo 0.015937347 mm |
| the same triplet with the dispersive N-SK16 preset | same | RMS **0.010743745 mm**, geo 0.015937765 mm; EFL F 50.043970, d 50.001386, C 50.019852 mm; F−C spot spread at 5° **0.002976 mm** (constant-index model: 0.091493) |
| independent cross-check | `tests/cross_check.rs` | engine vs from-scratch tracer: EFL **50.001377893984** both, ENP **7.340192719296** both, RMS **0.010743470205** both, max radius **0.015937346673** both (1e-12) |
| spot/fan behaviour, multi-wavelength | `tests/spot.rs` | centroid = paraxial image height (8.7636 vs 8.7361 mm at 10°); EFL F 51.747091, d 50.001378, C 49.310422 mm; odd-symmetric axial fan |
| model, builder, block reasons | `tests/model.rs` | rows/vertices (0, 4, 99 mm), mirror fold, unknown glass with suggestion, invalid rows, absorb, miss, conjugate mismatch |
| singlet sized to its marginal-ray height | `src/footprint.rs` unit tests | back surface **4.999995 mm** for a 5 mm stop (1e-4 of the hand value) |
| off-axis ring dominates the footprint | same | 2.0 mm axial → **4.304817 mm** at a 10° field = 2 + 20·tan(asin(sin 10°/n)) |
| margin scales, fixed rows untouched, clipping reported | same | 1.1× exactly to 1e-12; a pinned 1 mm row stays 1 mm with `blocked > 0`; a solved stop, an empty field list, a margin < 1 and a wrong-conjugate field are refused |
| Cooke triplet footprint | `tests/footprint.rs` | **8.876160 / 8.401399 / 6.617531 / (stop 6) / 6.561293 / 7.039324 mm** for fields 0°/5°/10° at the d line, 51 rays, 0 blocked; every row needs more than tpt's 6 mm (front surface +47.9%) |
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
  or edge-thickness constraint on the solved value, no "keep the semi-diameters
  monotone along the beam" tidy-up, and obliquely seen surfaces get a circular
  clear aperture even when the beam footprint on them is elliptical (a circular
  aperture of the largest radial height always contains the footprint, so it is
  conservative).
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
* **Aiming robustness.** The aimer is a damped Gauss–Newton with a numerical
  Jacobian from the paraxial start; it converges in 1–4 iterations for every case
  tested (to 1e-9 mm or better) but has no multi-start fallback for very wide
  fields. `AimOutcome::converged` reports the truth, and `Launcher::launch` never
  fails because of aiming.
* **Telecentric object space.** An entrance pupil at infinity is treated as the
  first surface plane for the launch; a genuine telecentric launch parameterisation
  belongs with the robust aimer.
* **Not in this milestone** (by the task): PSF, MTF, Seidel sums, Zernike fitting,
  `serde` support, multiconfig, optimisation/derivatives. Also unmodelled:
  wavelength sets with weights (analyses take one λ at a time) and non-circular
  stops for the paraxial pupil solve (which uses `Aperture::max_radial_extent`).
