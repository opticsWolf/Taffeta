# Coating-side audit of `bd4f01d`

The audit used the `bd4f01d` fixtures, Rust 1.100.0 on Windows, and a release
Python wheel built from the workspace. I read `git show bd4f01d` and §6 of
[the coating-side report](coating-side-report.md). The temporary Rust probes
copied the integration fixtures so they could change one variable at a time.

## 0. In-coupling face and other solid boundaries

**Correct media order. Bug in wedge validation.**

`Frame::looking_along` puts its input axis along local `+z`. The planar conic
has geometric normal along local `−z`, and `make_hit` sets
`front_face = direction.dot(geometric_normal) < 0`. Thus a ray moving outward
from the plate is a front hit. An incoming ray has a negative dot product with
the outward axis, is a back hit, and `SceneSurface::media(false, λ)` returns
`(back, front)`. The correct constructor order is `(plate, prism)`.

For outward unit normal **a** and guided direction **g**, the target tangential
optical momentum is `n_plate × [g − (g·a)a]`.
`launch` computes the prism-side unit direction by conserving that component
and choosing the same crossing sign as **g**. The forward trace applies the
inverse index ratio and conserves the identical component. At zero wedge,
`g = (0.8, 0, 0.6)` on MinusX and the prism ray has
`d_z = 1.75/1.70 × 0.6`. With swapped media the tracer multiplied that
component by `1.75/1.70` again, giving `n_plate × sqrt(1 - d_z(out)^2) =
1.3507252763`. With corrected media the integration test measured
`1.3999999999999997` on all five launch rays.

Refraction orients the normal against its direction argument. It can therefore
return a direction for the wrong crossing if `g·a >= 0`. On every edge, for a
guided angle θ and wedge tilt α, `g·a = sin(α − θ)`. For equal indices and a
60° wedge with the 53.13° design, the previous solver returns the guided ray
unchanged, with `g·a ≈ +0.1196`. A back-side launch along that ray cannot hit
the face. The fix validates the outward tilt range and requires both prism and
guided directions to cross toward the plate. The regression checks valid,
grazing, reversed, and invalid tilts on every edge.

`rg -n 'looking_along' crates -g '*.rs'` finds the coupler and edge walls
among the production waveguide builders. `EdgeWalls::surface` uses the outward
axis and stores `(plate, ambient)`. Extruded prism sides use the outward section
edge normal and the ends use ±z, each with `(prism, ambient)`. The roof prism
builds through `PolyhedronBuilder`, which checks its outward winding against
the centroid, uses that normal for local `+z`, and stores
`(solid, ambient)`. The plate's two horizontal faces share `+z` and already
use `(ambient, plate)` on the bottom and `(plate, ambient)` on the top.

```text
cargo test -p taffeta-waveguide --test coupler --test roof_prism --test prism --test coating_side -- --nocapture
```

## 1. Film grade

**Correct redesign. The uniformity claim needs a narrower test.**

At thickness 1.5 mm, elementary geometry gives a same-face bounce pitch
`2 t tan θ` of 4.0000 mm at 53.1301°, versus 3.64184 mm at the
50.5197° swapped-media launch. The round numbers in the earlier report
approximate these results. The fixed facet has its surface tilted by
26.5651° from the plate normal. The main upward pass therefore hits its
normal at 63.43495° after the fix and 66.04537° before it. Both angles exceed
the glass-to-SiO₂ critical angle `asin(1.46/1.75) ≈ 56.54°`.

The layer is an evanescent barrier in that band. Its reflectance rises with
thickness, and the corrected main pass has a **lower** reflectance at every
tested film thickness. The independent single-layer power averages at 20,
30, 50, and 60 nm are 1.852%, 4.102%, 10.844%, and 15.108% at the
design angle, versus 2.438%, 5.374%, 13.999%, and 19.322% at the old
main-pass angle. The 63.43° value is an operating angle. The sweep does not
support calling it the peak of the barrier response. Each rise over the
thickness of the plate sweeps 1.250 mm in facet-centre coordinates at the
corrected angle versus 1.071 mm before, using
`t tan θ − t tan(θ_design/2)` and the 1.2 mm facet spacing. Bounce pitch,
crossing phase, and per-crossing reflectance all change. The report's claim
that the same grade over-depletes based on pitch alone is unsupported.

I swept the bench's film endpoints at the corrected launch with all other
parameters fixed (`cargo test -p taffeta-waveguide --test audit_facet_array
audit_grade -- --nocapture`, temporary variant of `facet_array.rs`).

| Film (nm) | Delivered, cutoff `1e-6` | Min/max | Nine-point |
|---|---:|---:|---:|
| 20 → 50 | 0.410155 | 0.314748 | 0.314748 |
| 30 → 60 | 0.529483 | 0.465841 | 0.466365 |
| 30 → 65 | 0.554422 | 0.455548 | 0.455548 |
| flat 45 (matched mean) | 0.537400 | 0.272844 | 0.552154 |
| flat 50 | 0.587103 | 0.206266 | 0.502444 |
| flat 60 (previous control) | 0.665414 | 0.111358 | 0.316361 |

The 30 → 60 grade improves minimum-to-maximum uniformity at similar
throughput to the mean-matched 45 nm control. The nearby 30 → 65 grade passes
the same floors. The matched control does better on the nine-point metric,
so the causal fixture claim is specifically about worst-bin uniformity. Even
the old 20 → 50 grade beats its old flat-50 control on min/max, contrary to a
blanket reading of “worse than doing nothing.” Both tests now compare min/max
at equal mean film thickness and retain the separate absolute nine-point
floor. Python independently reproduced the flat-45 min/max and nine-point
ratios at its `1e-4` cutoff. Its `examples/facet_waveguide.py` printed the
updated ledger (0.527050 delivered, 0.210240 edge, 0.206799 escaped,
883.6 interactions/ray) and the uniformity line
`min 0.0450 max 0.0966, min/max 0.4658` with an energy gap of `2.0e-15`.
The ignored release test `cargo test --release -p taffeta-waveguide --test
facet_array the_tree_size_table -- --ignored --nocapture` reproduced all
20 updated interaction counts, including 2,914,973 (40 facets, `1e-10`)
and 6,191,992 (the two-axis fixture, `1e-10`).

## 2. Polarized H2 differential reference

**Needs change. The 32² dip is quadrature aliasing, and 64² and 128² agree by chance.**

I swept the deterministic pupil using the original fixture and measured both
the differential map and the unspread sum of hit energies whose centres lie
inside the eyebox. Both sums use the original ray weights, which total 1 at
every resolution. All-detector power measures hits on the full physical
detector aperture. The first six rows reproduce `bd4f01d`'s fixed absolute
cutoff of `1e-7`. The middle block scales the cutoff with the launched power
per ray. `TraceConfig::energy_cutoff` is absolute, so holding it fixed as
sample count increases can also remove more real paths. At 512² the
all-detector power fell to 0.659071 with the fixed cutoff.

| Pupil samples | Differential map | Raw in-box | All-detector |
|---|---:|---:|---:|
| 8², fixed cutoff | 0.146463 | 0.164831 | 0.683188 |
| 16², fixed cutoff | 0.146107 | 0.164831 | 0.683216 |
| 32², fixed cutoff | 0.127285 | 0.123683 | 0.682798 |
| 64², fixed cutoff | 0.137028 | 0.133955 | 0.682995 |
| 128², fixed cutoff | 0.137057 | 0.133971 | 0.682205 |
| 256², fixed cutoff | 0.134646 | 0.133925 | 0.682115 |
| 32², scaled cutoff | 0.127288 | 0.123685 | 0.682827 |
| 256², scaled cutoff | 0.134686 | 0.133965 | 0.682973 |
| 512², scaled cutoff | 0.135879 | 0.133968 | 0.682999 |
| Sobol 1,024, fixed cutoff, seeds 9/10/11 | 0.135253–0.135867 | 0.133963–0.133965 | 0.682957–0.682969 |
| Sobol 16,384, scaled cutoff, seeds 9/10/11 | 0.135579–0.135582 | 0.134167–0.134207 | 0.682992 |

The raw in-box sum dips even with differential spreading bypassed, and a
Sobol set at the same 1,024-ray budget removes the dip. The guided direction
is common to all launch rays. In the plane of the facet row, which surfaces
are hit and whether each delivery clears the eyebox boundary change abruptly
as the pupil coordinate crosses a path boundary. A tensor grid repeats the
same transverse samples across the facet span, so it can sample the same
side of a cut repeatedly. The all-detector sum barely moves when the cutoff
scales. These controls localize the dip to sampling through the finite box
and support keeping the differential weighting. Both the detector edge
and facet visibility contribute path cuts in this fixture.

I ran `cargo test -p taffeta-waveguide --test audit_differentials
audit_h2_grid -- --nocapture` with the temporary fixture variant. The test
now uses 16,384 fixed Sobol launch points with deterministic branch tracing.
Both methods use a cutoff of `6.4e-6` of each input ray's weight, so the
roulette bins and seeds retain their original settings. The final focused
test printed `roulette=0.137300 +/- 0.001287 vs det=0.135580 (rel=1.269%)`,
inside the existing test tolerance.

## 3. Scalar beam reweighting depth

**Bug. Reducing the test depth avoids a real silent error.**

I used the existing eight-facet splitter fixture with zero beam cutoff and
`MergePolicy::None`, which preserves signatures and leaves each beam visible.
For each depth I traced it, built the scalar table from the same launch, and
evaluated an empty `ScalarDesign` to test the default weights without changing
any coatings (`cargo test -p taffeta-waveguide --test audit_beam_reweight
audit_scalar_depths -- --nocapture`, temporary fixture variant).

| Max depth | Detector beams | Trace power | Scalar table power | Max absolute cell error |
|---:|---:|---:|---:|---:|
| 10 | 2 | 0.047183619088395 | 0.047183619088395 | 1.74e-18 |
| 11 | 3 | 0.047414634673160 | 0.047414634673160 | 1.74e-18 |
| 12 | 7 | 0.074747060668729 | 0.074743653480074 | 1.70e-6 |
| 13 | 13 | 0.088140124905633 | 0.088136717716977 | 1.70e-6 |
| 14 | 22 | 0.088308894054540 | 0.088304054018184 | 2.42e-6 |

A dense bundle of 60 ordinary rays across the same launch aperture, with
recorded steps, showed top-face refractions at `cos θ = 1` on deliveries from
depth 7 and at `0.936` from depth 12. Bottom-face reflections similarly use
`1` from depth 11 and `0.936` from depth 12. A depth-12 delivered beam had two
facet reflections and carried `5.544423719e-5`. Multiplying its area factor by
the first-observed weights from its signature reconstructed
`5.203704853e-5`. Independent Fresnel evaluation for `n = 1.75 → 1`
gives unpolarized `R = 0.0743801653` at normal incidence and
`R = 0.0797092035` at `cos θ = 0.936`. The ratio of their `R × (1 − R)`
factors is `0.93854747`, matching the ratio of reconstructed to traced
power for that beam. Depth 11 is the last unambiguous point in this
reproduction, with many more deliveries arriving at greater depths.
Other geometries can reach this failure earlier.

`BeamResult::record_observed_weight` keeps the first weight for an
`EventKey`, and `ScalarReweightTable::from_beam_result` applies that one value
as the default for every occurrence. The compatibility fix should refuse
construction on delivered paths whose single-key representation requires
different weights. Track the observed weight per event on surviving
signatures before monomial and geometry merging, then reject conflicts for
keys actually used in detector paths, with a round-off tolerance and the
offending key in the error. A trace-wide collision alone is insufficient
because a nondelivered path can win first insertion. An automatic fallback
would need an explicit API contract for its changed cost and valid design
overrides. For exact scalar support generalize the internal event identity
to incidence cosine **and front/back** (as in `CoatingQueryKey`), while
keeping the existing design override broadcast to all queries under its
public `EventKey` or exposing a separate angle-aware API. This is a
path-signature and public API design change. The audit leaves it open.

### Resolution of §3

The scalar table now retains each delivered branch's incidence cosine, side,
and observed weight. Refusing every multi-angle key would discard valid ghost
deliveries from depth 12 on this fixture. An empty design now reproduces the
full depth sweep through 14. A scalar design assigns an absolute branch
weight to all surviving queries under its public `EventKey`. Evaluation
multiplies defaults and overrides with the same sparse monomial representation,
using the paths and footprint geometry captured by the initial trace.
Re-solving a coating at evaluation time is the polarized table's contract.

Scalar history and its merge key carry one observation per distinct
branch query along the path. Cosines use their full floating-point bits.
More distinct queries can increase the number of live arrangements and
monomials. They add no per-evaluation coating calls.
The Rust event list and Python design keys and diagnostics continue to use
public events. Rust's `default_weights()` reports a representative
delivered weight for each public event. Each query retains its own default
internally. The trace's first-observation summary is diagnostic.

For custom interactions, incidence and side can still coincide while weights
differ, for example when branch weights depend on hit position or when a
custom interaction emits two branches of the same kind. Observations must
survive the merge to detect this. Table construction checks only delivered
queries, rejects a conflict larger than 32 machine epsilons relative to the
weights, and names the public key in the error. It also checks that the
signature reconstructs the traced detector power, so inputs such as partially
removing detectors cannot silently produce a wrong table.

M1c's spectral wrapper runs the polarized evaluator, sharing geometry for a
non-dispersive scene and tracing per wavelength for a dispersive scene. Its
coating queries carry side, media, and a cosine rounded at `1e-13`, and its
Jones edges retain the query and branch side. It distinguishes the two audited
cosines (1 and 0.936). The spectral sweep compared XYZ cells and delivered
power against full polarized retraces at three wavelengths. The largest
absolute XYZ cell difference was `2.60e-18`. Polarized query and rotation
quantization can still coalesce values within their resolution. An uncoated
reflector also uses the first recorded weight for its polarized query, which
assumes a deterministic weight at fixed incidence and side. The spectral
sweep covers the built-in interactions of the audited fixture.

## 4. Ray-tube sheets and energy

**Correct count. The overlap explanation needs change.**

`Eyebox::irradiance_map` groups hits by `DetectorHit::path_key`. The key
tracks interaction history and is unrelated to detector footprint overlap.
I reversed just the coupler's front/back materials and re-ran the same
40-facet tube fixture at the same `1e-5` absolute cutoff on both launches
(`cargo test -p taffeta-waveguide --test audit_irradiance_tubes
audit_tube_sheets -- --nocapture`, temporary fixture variant).

| Launch | Grid | Keys / sheets | Live tubes | Torn tubes | Delivered |
|---|---:|---:|---:|---:|---:|
| Corrected | 12² | 30 / 30 | 2,244 | 836 | 0.367661125029 |
| Swapped | 12² | 53 / 53 | 1,474 | 1,826 | 0.420720982822 |
| Corrected | 24² | 66 / 66 | 8,740 | 5,244 | 0.355380007476 |
| Swapped | 24² | 84 / 84 | 7,222 | 6,670 | 0.420795914291 |

Every key at 12² corresponded to a recorded history with a single facet
reflection. The old launch sampled 24 different reflecting facets, and
the corrected launch sampled 18. Later facets can each yield several keys
when hit after different histories. The new plate bounce pitch of 4 mm
advances exactly ten 1.2 mm facet pitches every three same-face bounces.
Changing that phase sequence changes which histories the launch grid samples.
The three-bounce periodicity is consistent with the new primary facet
indices recurring in groups ten apart. Fewer keys were observed before tube
construction. The denser grid finding 66 sheets also rules out reading 40
facets as an upper bound.

At 12² the corrected map integrates to `0.359091389883` including
`0.109325912219` in margins. Adding `0.008569735146` outside and zero
unmeshed closes detector delivery within `3.39e-15`. The whole trace's
ledger sums to `0.9999999999999994` for `0.9999999999999974` launched.
The test now checks the reported sheet count against the number of detected
keys and uses `>= 25` solely as a coverage floor for this 12² stress
fixture. It retains the checks for torn tubes, margin energy, and energy closure.

## 5. Detector Stokes accumulation

**Bug in aggregate basis. The inequality is valid, and cancellation is a coordinate artefact.**

`trace.rs` computes each hit's Stokes from the world field in the local
incidence pair. In this coplanar fixture, oblique arrivals have s along y,
whereas a normal arrival triggers the fallback transverse axis along x.
The same physical linear y field then appears as p. A simultaneous sign
flip of both basis vectors leaves all four Stokes parameters unchanged,
so “parity” alone does not explain an S1 reversal.

In a two-ray, one-bin probe with an index-matched oblique entrance to set both
input fields to y, the normal hit reported `(0.5, −0.5, 0, 0)` and the
oblique hit reported `(0.5, +0.5, 0, 0)`. The world fields were identical,
`(0, −0.7071067812, 0)`. The current `Eyebox::deposit` gave
`(1, 0, 0, 0)`. Recomputing each hit in the same detector x/y analysis frame
before deposition gave `(1, −1, 0, 0)` to round-off. I ran
`cargo test -p taffeta-waveguide --test audit_coating_side audit_stokes_basis
-- --nocapture` for this temporary probe.

The Python fixture reproduced a maximum absolute S1 deficit of
`0.000237369886`, about 0.155% of the brightest-bin S0. The largest
*per-bin relative* deficit was 77.7% in a dim bin. The loosened
`abs(S1) <= S0` is a valid bound for sums of physical Stokes vectors, even
when expressed inconsistently. The test retains it, plus the component and
roulette checks, and drops the assertion that cancellation must occur.

A detector polarization map should express each contribution in a defined
analysis frame before accumulating it. For near-collinear beams, choose
the detector axes with a consistent handedness projected or transported
into each transverse plane, and rotate or recompute Stokes there. For wide
angles the detector model must specify whether it transports polarization
to a common reference direction with power preserved, or measures fixed
detector-plane components with the appropriate projection and response.
Sum incoherent contributions after the transformation. A per-hit Stokes
vector can still be documented in its incidence basis. This detector API
and recording change is left open.

### Resolution of §5

The ray tracer records the arrival direction with the world field.
`DetectorHit::stokes` remains in the hit's incidence basis. The eyebox
transports the field to detector-local +z by the shortest rotation and
reads it on detector x and y, with x × y = +z. A ray arriving along -z
uses the half-turn about detector x. This ideal detector model describes
polarization with the traced power at every angle. A fixed detector-plane
projection would give different responses to orthogonal input states at
oblique incidence and would require an angular detector response model.
The map adds the transported Stokes vectors incoherently and preserves
each hit's original S0.

The two-ray probe now gives `(1, -1, 0, 0)` to round-off. The wide-angle
test checks the Malus-law power and both linear Stokes components in a
rotated detector frame. Orthogonal input pairs yield zero net polarization
throughout the sweep. The Python coplanar-facet fixture again requires
`S1 = -S0` to round-off in every bin.

## Verification gate


**`cargo fmt --all --check`** exited 0 with no output.

**`cargo clippy --workspace --all-targets -- -D warnings`**

```text
    Checking taffeta-py v0.2.0 (C:\Users\Main\orca\workspaces\Taffeta\coating-side-audit\crates\taffeta-py)
    Finished `dev` profile [unoptimized + debuginfo] target(s) in 9.88s
```

**`cargo test --workspace`**

```text
   Doc-tests taffeta_waveguide

running 1 test
test crates\taffeta-waveguide\src\coupler.rs - coupler (line 25) ... ok

test result: ok. 1 passed; 0 failed; 0 ignored; 0 measured; 0 filtered out; finished in 0.01s

all doctests ran in 1.19s; merged doctests compilation took 1.11s
```

Workspace totals across test result lines were 1,227 passed, 0 failed,
and 79 ignored.

**`RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps`**

```text
    Finished `dev` profile [unoptimized + debuginfo] target(s) in 5.01s
   Generated C:\Users\Main\orca\workspaces\Taffeta\coating-side-audit\target\doc\taffeta\index.html and 8 other files
```

**`cargo check -p taffeta-py`**

```text
    Checking taffeta-py v0.2.0 (C:\Users\Main\orca\workspaces\Taffeta\coating-side-audit\crates\taffeta-py)
    Finished `dev` profile [unoptimized + debuginfo] target(s) in 4.71s
```

The targeted Python suite on the rebuilt release wheel also passed.

```text
...........                                                              [100%]
11 passed in 0.19s
```
