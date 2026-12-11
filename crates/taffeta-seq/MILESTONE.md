# taffeta-seq — sequential ray tracer, first milestone

Report of the `taffeta-seq` port (area `seq`, `collect/seq/MANIFEST.md`).
Everything below is inside `crates/taffeta-seq/`; no other crate, the root
`Cargo.toml`, `Cargo.lock`, `collect/` or `NOTICE.md` was touched, and nothing
is committed.

## 1. Modules and public API

| Module | What it is |
|---|---|---|
| `lib.rs` | crate root: module map, re-exports, a runnable example doc test |
| `error.rs` | `SeqError` (`thiserror`) with `From<taffeta_core::Error>`, `Result` |
| `system.rs` | the model: `Conjugate`, `SurfaceAction`, `SeqSurface`, `SequentialSystem` (`validate`, `frames`, `resolve`), `ResolvedSurface`, `ResolvedSystem` |
| `trace.rs` | the real trace loop: `BlockReason`, `SurfaceRecord`, `TraceResult`, `trace`, `trace_through` |
| `paraxial.rs` | `ParaxialSurface`, `ParaxialSystem` (y–nu trace, `abcd`, `efl`, `bfl`, `focus_distance_from`, `magnification`, `entrance_pupil`, `exit_pupil`, `f_number`, `working_f_number`, `marginal_launch_height`, `marginal_states`, `chief_ray`, `paraxial_image_height`, `properties`), `PupilSize`, `ParaxialProperties` |
| `abcd.rs` | `free_space`, `thin_lens`, `refracting_surface`, `mirror`, `keplerian_telescope` (tpt, kept; mirror sign adapted to core) |
| `field.rs` | `Field` (angle / object height), `FieldGroup`, `Pupil` (normalized), `direction_from_angles` |
| `aiming.rs` | `AimingMode`, `AimOutcome`, `Launcher` (`launch`, `aim`, `trace`, pupil radius override, tolerance, iteration cap) |
| `analysis/mod.rs` | module map and re-exports |
| `analysis/sampling.rs` | `PupilPattern` (hexapolar, rectangular, cross), `FanAxis`, fan points |
| `analysis/spot.rs` | `SpotDiagram`, `SpotPoint`, `RayFan`, `FanPoint`, `statistics` (centroid, RMS, geometric radius) |
| `analysis/opd.rs` | `Wavefront`, `PupilSample`, `OpdFan`: OPD against the chief ray with a reference sphere at the exit pupil, wavefront RMS/PV |
| `builder.rs` | `Row`, `MediumSpec`, `SystemBuilder` (radius, thickness, material, semi-diameter, conic, mirror flag, tilt/decenter) |
| `presets.rs` | `plano_convex`, `cooke_triplet_50mm`, `double_gauss_100mm` |

Units are millimetres, nanometres and `f64` throughout; vectors are
`taffeta_core::{Vec3, Vec2}`. Every trace takes its wavelength, and every index
comes from the surface's `Arc<dyn Material>` at that wavelength, so one resolved
system serves any number of wavelengths. `missing_docs` is satisfied: clippy
reports zero warnings for `--all-targets`.

## 2. Tests

`cargo test -p taffeta-seq`: **73 tests in 12 targets, all passing** (25 lib, 47
integration, 1 doc test).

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
| independent cross-check | `tests/cross_check.rs` | engine vs from-scratch tracer: EFL **50.001377893984** both, ENP **7.340192719296** both, RMS **0.010743470205** both, max radius **0.015937346673** both (1e-12) |
| spot/fan behaviour, multi-wavelength | `tests/spot.rs` | centroid = paraxial image height (8.7636 vs 8.7361 mm at 10°); EFL F 51.747091, d 50.001378, C 49.310422 mm; odd-symmetric axial fan |
| model, builder, block reasons | `tests/model.rs` | rows/vertices (0, 4, 99 mm), mirror fold, unknown glass with suggestion, invalid rows, absorb, miss, conjugate mismatch |

### The Cooke spot number, honestly

`0.010743470 mm` is the on-axis RMS radius for the tutorial's aperture
(entrance pupil diameter 10 mm) at 587.5618 nm with the image plane at the
prescription's 43.5928 mm. It is pinned by `tests/cross_check.rs`, a
from-scratch tracer (own sphere intersection, own Snell, own hexapolar
sampling, own Sellmeier fit) that agrees to every printed digit.

Optiland's tutorial reports **0.03120 mm** for this design at 588 nm, and that
number is *not* reproduced here. It cannot be, from the collected prescription:
the tutorial publishes neither its semi-diameters nor its final image distance,
and tpt's uniform 6 mm semi-diameters already clip a beam that fills its own
stop (the marginal ray reaches 6.04 mm at surface 2, so 66 of 127 rays are lost).
Filling the stop therefore leaves a *smaller* spot (0.010449956 mm), not a
larger one. Reproducing the tutorial exactly needs auto-sized clear apertures,
which is a later "footprint solve", not a trace defect.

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

* **Preset glasses.** `taffeta_materials::presets()` has no SK16, N-SF5, S-LAM3 or
  S-BAH11. The tests build a catalogue with SK16 as a constant d-line index (as the
  collected tpt reference test does) and the other three from their datasheet
  Sellmeier fits. The materials area should own those fits.
* **Semi-diameters.** tpt's uniform 6 mm clear apertures clip a pupil that fills
  the declared stop, which is why Optiland's published spot radius is not
  reproducible (see §2). Auto-sizing clear apertures from the ray footprint is the
  missing solve.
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
