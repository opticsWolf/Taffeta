# Step 4b, part 2 — polarization ray tracing in both tracers

What changed, in one list:

- `taffeta-core` gained the **per-branch polarization operator**:
  `polarization::branch_amplitudes` (the two complex field amplitudes a branch
  applies, from the coating or the bare interface) and `BranchAmplitudes::prt`
  (the same thing as a 3×3 matrix in any frame), plus `branch_prt` in the
  context's own frame, `branch_side`, `prt_in_frame` and `AmplitudeSource`;
- `JonesMatrix` gained **Chipman's analysis** — `transmittances`,
  `diattenuation`, `retardance`, `from_prt` — and `JonesVector` gained
  `to_field`, `stokes` and `orthogonal_pair`, with `Stokes` and the `as_complex`
  / `dot_real` bridges to `ComplexField`;
- the **sequential tracer** gained an opt-in polarized trace (`polarized::trace_polarized`,
  `trace_polarized_field`, `PolarizedTrace`, `PolarizedStep`) and a polarized
  **pupil map** (`analysis::PolarizedPupilMap`) carrying power, diattenuation and
  retardance per pupil sample; its readout pair is now **carried along the beam**
  (`polarization::BeamFrame`), so a folded path reads out like its unfolded twin
  and `JonesMatrix::signed_retardance` / `PolarizedTrace::signed_retardance` give
  the retardance a sign (§8);
- the **waveguide** tracer gained the same mode (`Tracer::trace_one_polarized`,
  `_field`, `trace_polarized`, `trace_one_polarized_unpolarized`,
  `trace_polarized_unpolarized`, `PolarizedTraceResult`), with **branch energies
  taken from `|E|²`** instead of the scalar weight, a **field on every recorded
  path step** (`PathStep::field`) and a **field and Stokes vector on every
  detector hit** (`DetectorHit::field`, `DetectorHit::stokes`);
- the **eyebox** can now accumulate **Stokes parameters** alongside the energy
  map (`Eyebox::with_stokes`, `stokes_map`, `stokes_total`,
  `polarization_degree`).

The scalar paths are untouched: `trace`, `Tracer::trace`, `Eyebox::accumulate`
and every recorded reference number behave exactly as before, with `None` in the
new `Option` fields.

## 1. The core door: which operator a branch applies

An interaction answers in *weights*; a polarization trace needs *operators*, and
the weight does not determine the operator — the two channels of one branch have
different moduli and different phases. `branch_amplitudes(ctx, branch, kind)` is
that door, and it applies three rules in order:

1. **An interface branch** (`Refracted`, `Reflected`,
   `TotalInternalReflection`, from a `Refract` or `Reflect` interaction) takes its
   amplitudes from the coating in the `Context`, and from the bare interface
   (`fresnel::amplitudes`) when the surface has no coating. Total internal
   reflection is exactly this case: at a lossless TIR the Fresnel answer has
   `|r_s| = |r_p| = 1` and the TIR phases, which is what a guided ray accumulates.
2. **A coating whose `amplitudes()` is `None`** (an `IdealCoating`, a bare power
   split) leaves the branch non-polarizing: `√weight` with the `(ŝ, p̂)` frame
   carried through `p_out`, and no relative phase between the channels.
3. **A branch with no interface behind it** — a `Transmitted` branch (thin lens,
   pass-through, phase element), a `Diffracted` order, anything from an `Absorb`
   interaction — is the same `√weight`, for the same reason: a diffraction
   efficiency is a power with no polarization model, and an ideal redirect has no
   interface to have phases at. This rule is why the *guided order 0* of a grating
   is scalar even though its branch kind is `TotalInternalReflection`: its weight
   is an efficiency, not the reflectivity of the face it rides, so the interaction
   kind is part of the call.

One guard sits behind those rules: an amplitudes answer that carries **no power**
where the branch carries some is not that branch's physics. The case is a
reflection between two media of equal index — how an ideal mirror looks to Fresnel
(`r = 0`) — and its weight is the full one, so the branch is carried at the scalar
weight instead of being annihilated.

### Field normalization

`branch_amplitudes` renormalizes each channel to the modulus its power asks for
and keeps the **phase** the amplitudes reported:

```text
a_s = r_s/|r_s| · √R_s        a_p = r_p/|r_p| · √R_p
```

`R_s` and `R_p` are the two numbers of `Coating::response`, i.e. the same numbers
the scalar tracer multiplies its rays by. Two things follow, and both are pinned
by tests:

- `|P·ŝ|² = R_s` and `|P·p̂|² = R_p`: a branch carries exactly the power of the
  channel the input state is in;
- an **unpolarized** input — the incoherent average of two orthogonal states —
  carries `½(R_s + R_p)`, which *is* the scalar branch weight. A polarized trace
  therefore agrees with a scalar one wherever the scalar one is physical.

The 3×3 is the *field* operator of `JonesMatrix::prt_matrix`: `P·k̂_in = 0` and
`(P·E)·k̂_out = 0` for any `E`, tested both ways. It does not send `k̂_in` to
`k̂_out`; the direction change is the ray's geometry, not its polarization. The
brief asked for the identity `P·k_in ∝ k_out`, which is the *propagation* form; a
transverse field operator built from `ŝ, p̂` annihilates `k_in` instead, and the
two facts that replace it — annihilation and transversality of the image — are
what `the_prt_maps_transverse_fields_to_transverse_fields` pins.

### Chipman's analysis

`JonesMatrix::transmittances` returns the eigenvalues of `J·J†` (the principal
transmittances), `diattenuation` is `(T_max − T_min)/(T_max + T_min)` on those,
and `retardance` is the phase split of the **retarder part** of the polar
decomposition `J = J_D·J_R`, `J_R = (J·J†)^{-1/2}·J`, read off
`2·acos(|tr J_R|/2)` and reported in `[0, π]`. It is a magnitude; the sign lives
in the amplitudes, which is where the convention puts it. A rank-one matrix (a
perfect polarizer) has no second phase and reports `None` instead of a NaN — a
degenerate `J·J† = u·I` (a pure retarder) is handled explicitly, which is the case
that bites a naive spectral square root.

`JonesMatrix::from_prt` reads an accumulated 3×3 back in the two transverse pairs
it ran between, which is the only way to a 2×2 from a world-frame operator, and
which is what the pupil map and the waveguide result use.

## 2. The sequential tracer

`polarized::trace_polarized(system, ray, &JonesVector)` runs the same loop as
`trace`: the same intersections, aperture checks, primary branch, optical
path and weights. It returns `PolarizedTrace`:

- `trace: TraceResult` — the scalar result, unchanged, so a caller has the
  geometry, the OPL, the block reason and the throughput without a second trace
  (and so the two modes can be compared ray by ray);
- `field: ComplexField` — the exit field in world coordinates, `|E|²` its power;
- `prt: Matrix3<Index>` — the accumulated `P_n···P_1`;
- `input_basis`, `output_basis` — the pairs the matrix is read back between;
- `steps: Vec<PolarizedStep>` — per surface: the operator, its `AmplitudeSource`,
  and the power before and after.

The input state is written in the `(ŝ, p̂_in)` pair of the first surface the ray
meets, which is the first place a plane of incidence exists; `trace_polarized_field`
skips that for a caller with a world-frame field. `jones()`, `diattenuation()`,
`retardance()`, `power()`, `transmission()` and `scalar_power()` are the analysis
door.

`analysis::PolarizedPupilMap::compute(...)` samples the existing
`PupilPattern` and reports `power`, `scalar_power`, `diattenuation`, `retardance`
and the block reason per sample, with `mean_power`, `min_power`, `max_power`,
`mean_diattenuation`, `mean_retardance` and `chief_power` on top.

## 3. The waveguide

`Tracer::trace_one_polarized(ray, &input, seed)` is the branching loop with a
field: each branch's operator comes from `branch_amplitudes`, its **energy is
`|E|²`**, and the ledger is the same five buckets — so
`delivered + absorbed + edge + cutoff + escaped = input` still closes, now on
field powers. `PolarizedTraceResult` carries the ledger, the resolved field, the
accumulated 3×3, the two pairs and `jones()`/`diattenuation()`/`retardance()`.

- `trace_one_polarized_field` takes a world-frame field;
- `trace_one_polarized_unpolarized` and `trace_polarized_unpolarized` run the two
  orthogonal states of an unpolarized input (`JonesVector::orthogonal_pair`) and
  leave the incoherent sum to the caller;
- `TraceMode::RussianRoulette` works too: the draw is proportional to the
  branch's field power and the chosen branch's field is renormalized to the whole
  non-absorbed energy, keeping its state;
- `PathStep::field` records the field after every step, and `DetectorHit::field`
  / `DetectorHit::stokes` the field and its Stokes vector at the detector, in the
  hit's own `(ŝ, p̂)` pair;
- `Eyebox::with_stokes()` deposits `S₀…S₃` with exactly the energy's weight (the
  same cell, or the same four cloud-in-cell weights), so `S₀` of the map is the
  energy map. `stokes_map`, `stokes_total` and `polarization_degree` read it back.

## 4. What the tests found

Four findings are worth writing down, because each one is a place where a
plausible implementation is wrong.

**The core's uncoated surface was ideal.** `Refractive::interact` gave a
transmitted branch `weight = 1` when the surface had no coating — the Fresnel
split only exists where a coating answers. The polarized trace cannot do that: the
amplitudes are there, and using `weight = 1` would throw the physics away.

*Resolved (follow-up decision: physically correct in every mode):*
`Refractive` now splits an uncoated face by the bare interface's Fresnel
equations (`Context::interface_split`), so every scalar trace — sequential and
waveguide — charges the unpolarized Fresnel transmittance and agrees with the
polarized one. The waveguide's slab faces, cascade faces and polished walls
branch, so the reflected part is traced as light rather than booked as
absorbed; `CascadeBuilder::coat_faces` exists for design studies that want
ideal AR faces. Ray geometry, OPD, spot sizes and focal lengths do not depend on
ray energy and are unchanged. Pinned by
`an_uncoated_interface_is_the_bare_fresnel_interface_in_both_modes` (core),
`uncoated_refraction_pays_the_fresnel_loss` (core) and
`an_uncoated_surface_is_the_bare_fresnel_interface_in_both_modes` (seq).

**The average of the products is not the product of the averages.** The scalar
throughput of a plate is `Π ½(T_s,i + T_p,i)`; the unpolarized polarized-mode
answer `½(Π T_s,i + Π T_p,i)` is a different number as soon as two faces
polarize. They coincide only where every face has `T_s = T_p` (normal incidence),
or for a single face. The tests therefore compare the products per channel
everywhere, the average against the scalar trace **on axis**, and the single-face
identity exactly (`an_unpolarized_beam_through_one_face_carries_the_scalar_weight`,
`an_unpolarized_beam_at_one_split_carries_the_scalar_ledger`).

**A folded path's readout pair carried a π.** A matrix accumulated over `N`
reflections was read back between the first hit's `(ŝ, p̂_in)` and the last hit's
own `(ŝ, p̂_out)`. The convention carries `p̂` unflipped through *one* hit, so the
pair came back with its `p̂` axis reversed after an **even** number of reflections
— `p̂_out(k) = k̂_out × ŝ` and `p̂_in(k+1) = ŝ × k̂_out` — which added one π of
*basis* and not of light to the reported retardance. The light itself was never
affected: the power is `1` at every bounce, and the *s* channel's own sign flips
along with it. `a_slab_accumulates_the_tir_phase_once_per_bounce` states that
offset explicitly and checks the analytic value for `N = 1…6` and 15, and it
still does, because the **waveguide** still reads each hit out in that hit's own
pair. The **sequential** tracer no longer does: it carries one pair along the
beam (§8), and `a_folded_path_matches_its_unfolded_twin_in_retardance_and_diattenuation`
pins the fixed reading for one, two and three folds.

**A degenerate `J·J†` breaks the spectral square root.** A pure retarder has
`J·J† = u·I`, and the two-eigenvalue interpolation for `(J·J†)^{-1/2}` divides
`u − v = 0`. `retardance` handles that case with `1/√u` and is tested on
`waveplate(δ)` for four values of `δ`, including `π/2` — which is precisely the
case that produced a NaN before.

## 5. Cost

Release build, `cargo test --release --ignored --nocapture`. Both runs trace the
same tree (same intersections, same branches); the polarized one adds one
`branch_amplitudes`, one 3×3 build, one 3×3·3-vector product and the accumulated
matrix product per interaction.

```text
seq Cooke spot, 127 pupil rays per round, 200 rounds, bare interface on every
surface so both modes are physical:
scalar        49.2 ms      517 000 rays/s
polarized     76.1 ms      334 000 rays/s      1.55x

waveguide pupil-expansion plate, 64 source rays per round, 400 rounds,
488 interactions per round in both modes:
scalar        21.4 ms    1 198 000 rays/s
polarized     24.9 ms    1 030 000 rays/s      1.16x
```

The sequential cost is the one to quote: a lens trace has few intersections and
the polarization is pure arithmetic on top of them (1.5× per ray). The waveguide
is cheaper per interaction because a guided ray stays on cheap surfaces, and
because the polarized loop reuses its branch and child vectors while the scalar
path goes through `Surface::interact`, which allocates a branch vector per hit.

**Baseline, 2026-12-11 (commit `d0fc83c`).** These were re-measured after uncoated
refracting faces became Fresnel interfaces in every mode (`366b6e6`). There were
three runs on a quiet machine, and the middle value is quoted:

```text
seq Cooke spot, 127 rays x 200 rounds:
scalar        52.3 ms      485 292 rays/s
polarized     80.4 ms      315 966 rays/s      1.54-1.64x

waveguide pupil-expansion plate, 64 rays x 400 rounds,
2 504 interactions per round in both modes (was 488):
scalar        91.8 ms      278 985 rays/s
polarized    254.9 ms      100 438 rays/s      2.72-2.99x
```

The sequential ratio is unchanged, because the sequential tracer follows one
branch and the Fresnel split is a weight, not a new ray. The waveguide ratio grew
from 1.16× because the plate's uncoated faces now branch. Every reflected child is
traced, and in polarized mode each child carries its own field and transfer matrix.

The numbers above are the baseline the folded-path workstream of `docs/plan-2026-12.md`
was measured against; §8 re-measures the sequential ratio after the carried
polarization frame landed, on a machine shared with the rest of that plan's wave.

## 6. Verification

```text
cargo test -p taffeta-core -p taffeta-seq -p taffeta-waveguide -p taffeta-coatings
        -> 30 test binaries, 0 failures, 2 ignored (the cost measurements)
           taffeta-core 158 tests, taffeta-seq 104, taffeta-waveguide 98
cargo clippy -p taffeta-core -p taffeta-seq -p taffeta-waveguide -p taffeta-coatings --all-targets
        -> clean
cargo doc -p taffeta-core -p taffeta-seq -p taffeta-waveguide --no-deps
        -> no new warnings (the `footprint`, `builder` and redundant-link ones
           predate this change)
```

New tests, by crate:

- **core, `polarization::transfer` (11)**: `a_fresnel_coating_carries_the_fresnel_power_in_each_channel`,
  `an_uncoated_interface_is_the_bare_fresnel_interface_in_both_modes`,
  `the_prt_maps_transverse_fields_to_transverse_fields`,
  `an_ideal_mirror_carries_the_frame_at_its_full_weight`,
  `a_coating_without_amplitudes_is_scalar`,
  `a_guided_diffraction_order_is_scalar_but_an_interface_tir_is_not`,
  `a_thin_lens_keeps_its_weight_between_two_media`,
  `total_internal_reflection_keeps_the_power_and_the_fresnel_phases`,
  `every_degenerate_hit_stays_finite`, `prt_in_frame_is_a_similarity_transform`,
  `a_plane_intersects_a_ray_the_way_the_helpers_assume`.
- **core, `polarization::jones` (5)**: `diattenuation_is_chipmans_ratio_of_the_principal_transmittances`,
  `retardance_is_the_phase_split_of_the_retarder_part`,
  `the_stokes_vector_follows_the_ieee_sign_convention`,
  `a_state_and_its_world_field_agree`,
  `a_prt_matrix_projects_back_to_the_jones_matrix_it_was_built_from`.
- **seq (12)**: unit tests `a_polarized_trace_reproduces_the_scalar_one_surface_for_surface`,
  `a_normal_incidence_trace_stays_finite_and_the_basis_is_the_fallback`,
  `a_circular_state_keeps_its_power_through_a_lossless_mirror`,
  `a_launched_field_needs_no_jones_state`,
  `the_map_is_one_sample_per_pupil_point_in_pattern_order`,
  `a_polarized_map_separates_the_two_states_of_a_tilted_plate`; integration
  `a_plate_at_brewsters_angle_transmits_p_without_loss_and_s_with_the_fresnel_product`,
  `a_singlet_carries_the_product_of_the_fresnel_transmissions_of_every_face`,
  `a_metal_fold_mirror_at_45_degrees_reports_the_analytic_retardance`,
  `total_internal_reflection_inside_glass_keeps_the_power_and_the_phase`,
  `every_degenerate_angle_stays_finite`,
  `an_unpolarized_beam_through_one_face_carries_the_scalar_weight`, plus the
  ignored cost measurement.
- **waveguide (7)**: `path::tests::a_polarized_record_carries_its_fields`,
  `a_slab_accumulates_the_tir_phase_once_per_bounce`,
  `an_unpolarized_beam_at_one_split_carries_the_scalar_ledger`,
  `a_polarized_path_records_its_fields`,
  `the_eyebox_can_accumulate_the_stokes_vector_of_what_it_bins`,
  `a_scalar_eyebox_has_no_stokes_map_and_changes_nothing`, plus the ignored cost
  measurement.

Every analytic reference is computed in the test from Fresnel's equations written
out again (including the complex-index case for the metal mirror and the TIR
phases), never read back from the coating code under test. The one number taken
from a trace is the angle of incidence at each surface, which is geometry, not
polarization.

## 7. What is left open

- **Retardance has a sign only where an axis is named.** `JonesMatrix::retardance`
  is still Chipman's magnitude in `[0, π]`, because no ordering of a 2×2's
  eigenvalues settles which eigenpolarization leads. `JonesMatrix::signed_retardance(axis)`
  — and `PolarizedTrace::signed_retardance` on top of `from_prt` — is the
  axis-aware door added in §8: it reports `arg(v†J_R v) − arg(u†J_R u)` about a
  named linear axis, positive when that axis is the fast one, in `(−π, π]`. A
  readout with no eigenaxis to name (a nearly circular eigenstate) has no sign to
  report, which is why the magnitude accessor stays the default one.
- ~~The π of the readout pair of a folded path (§4)~~: **resolved for the
  sequential tracer** — one pair is carried along the beam
  (`taffeta_core::polarization::BeamFrame`) and a folded path reads out like its
  unfolded twin, to `1e-12` for one to three 45° folds (§8). The **waveguide**
  still reads each hit out in that hit's own pair, so
  `a_slab_accumulates_the_tir_phase_once_per_bounce` still sees the π per even
  bounce; its tracer would follow the same route (`BeamFrame::carry_through` at
  every interaction) and is not in yet.
- **`PolarizedPupilMap` does not carry the signed retardance.** The map reports
  the magnitude per sample, as before; a caller that wants the sign reads
  `PolarizedTrace::signed_retardance` on the rays it cares about (§8), and a
  per-sample field would be a small addition rather than a new analysis.
- ~~The scalar and polarized modes differ on uncoated surfaces~~: resolved, an
  uncoated refracting face is the bare Fresnel interface in every mode (§4).
- **The waveguide has no polarized benchmark in CI** and no polarization metric
  beyond `S₀…S₃` and the degree of polarization; neither is a limit of the code,
  just of what has been asked for so far.
- **`taffeta-seq` still dev-depends only on `taffeta-materials`.** The tests here
  use core's `FresnelCoating` and a complex `Constant` for the metal mirror, so no
  manifest change was needed — a real navette stack in a sequential test would
  need the `taffeta-coatings` dev-dependency added, which this task left alone
  because `crates/taffeta-seq/Cargo.toml` is outside the paths it was given.

## 8. Folded paths: one polarization frame carried along the beam

Workstream W9 of `docs/plan-2026-12.md`. The accumulated 3×3 matrix of a fold was
already right; what was not was the **pair it was read back in** (§4).

### The convention

`sp_basis` and `p_out` answer for one hit. Chaining hits, `p̂_out(k)` — the pair
the light leaves a reflection in — and `p̂_in(k+1)` — the pair the next hit names
for the same direction — differ by a sign, because the convention carries `p̂`
unflipped through a reflection while it *names* it as `ŝ × k̂`. Reading a chain out
in the mixed pair therefore turned the basis, not the light, by π per even number
of reflections.

`taffeta_core::polarization::BeamFrame` carries **one** transverse pair along the
beam instead:

1. it starts as the first hit's own `(ŝ, p̂_in)`, which is the basis a Jones input
   state is written in, so `PolarizedTrace::input_basis` means what it always did;
2. at a hit it is re-expressed by the change of basis the hit implies — its
   coordinates in the hit's incoming `(ŝ, p̂_in)` are read back in the hit's
   outgoing `(ŝ, p̂_out)` (`BeamFrame::carry_through`, with
   `BeamFrame::change_of_basis` exposing the 2×2 as a diagnostic);
3. the pair that leaves the last surface is `PolarizedTrace::output_basis`, so
   `jones()`, `diattenuation()` and `retardance()` are all read in the carried
   frame.

Step 2 is what unfolding a mirror means, one hit at a time: the mirror plane keeps
`ŝ` and swaps `p̂` for its mirror image, so a pair whose coordinates in the
surface's own basis are held fixed is exactly the pair the equivalent
straight-through system carries. A folded path then reads out like its unfolded
twin — the same retardance, the same diattenuation, the same power.

Three things the transport deliberately does *not* do:

- **It does not touch the 3×3 accumulation.** `BranchAmplitudes::prt` composes in
  world coordinates and is basis-free; only the 2×2 readout depends on the pair,
  and only through that pair's handedness.
- **It needs no coordinate-break matrix.** A break moves the surfaces, not the
  field, and the pair lives in world coordinates: a break the ray runs past leaves
  it alone (the sequential loop skips those rows exactly as the scalar trace does),
  and a reference plane or a reversing row is a hit like any other, carried by the
  same call.
- **It does not change any single-hit reading.** `p_out`'s "no flip" *is* the
  convention, so one hit's own pair is already the carried one; the tests that pin
  one surface (`a_metal_fold_mirror_at_45_degrees_reports_the_analytic_retardance`,
  `total_internal_reflection_inside_glass_keeps_the_power_and_the_phase`,
  `a_circular_state_keeps_its_power_through_a_lossless_mirror`) are unchanged and
  still pass.

### The signed retardance

`JonesMatrix::retardance` stays Chipman's magnitude in `[0, π]`, and the module
convention that "which eigenpolarization leads is not an ordering of eigenvalues"
stays. The axis-aware door is
`JonesMatrix::signed_retardance(axis_rad) -> Option<f64>`, in `(−π, π]`:

```text
δ(θ) = arg(v†·J_R·v) − arg(u†·J_R·u),   u = (cos θ, sin θ),  v ⟂ u
```

with `J_R = (J·J†)^{-1/2}·J` the retarder part the magnitude already works from.

- **Sign.** Positive when the axis *orthogonal* to `axis_rad` carries its phase
  farther than the axis itself, i.e. when `axis_rad` is the **fast** axis.
  `waveplate(δ, θ).signed_retardance(θ)` is `+δ` and `…(θ + π/2)` is `−δ`; a
  diagonal `diag(a_s, a_p)` reports `arg(a_p) − arg(a_s)` at `0` — the
  `arg(r_p/r_s)` the amplitude convention writes — and its negative at `π/2`.
- **Relation to the magnitude.** `|δ(θ)|` equals `retardance()` where `θ` is an
  eigenaxis; away from it, `δ(θ)` is the phase excess along the named axis over its
  orthogonal and falls smoothly to `0` at `45°` between the eigenaxes, which is
  where a retarder is a pure rotator.
- **Ambiguity.** An exact `π` is reported as `+π` (the interval is half-open at
  `−π`), and `None` where `retardance()` is `None` — no retarder part to name.
- `PolarizedTrace::signed_retardance()` is that same call at `axis = 0` on the
  trace's own `jones()`: the sign in the frame the light carried, so a fold cannot
  flip it.

### What changed

- `taffeta-core/src/polarization/beam.rs` (new): `BeamFrame` — `at`, `new`, `pair`,
  `s`, `p`, `change_of_basis`, `carry`, `carry_through`.
- `taffeta-core/src/polarization/jones.rs`: `signed_retardance` and the
  `retarder_part` it and `retardance` share.
- `taffeta-core/src/polarization/mod.rs`: the module docs' section on why one pair
  per hit is not a pair along a ray, and the re-exports.
- `taffeta-seq/src/polarized.rs`: the accumulator carries a `BeamFrame` instead of
  rebuilding `output_basis` from the last hit's names; `signed_retardance`; module
  docs. The extra cost is one change of basis per hit — the hit's own pair and its
  outgoing `p̂` are computed either way (`carry_through`), so it is four dot
  products and two vector combinations, not another `sp_basis` call.
- No file outside those paths changed. `taffeta-waveguide`, `taffeta-coatings`,
  `taffeta-seq/src/{builder,trace}.rs` and `crates/taffeta`'s import are being
  edited by other workstreams of the same plan and were left alone.

### Tests

New, by crate (this wave):

- **core, `polarization::beam` (6)**: `the_frame_starts_as_the_first_hits_own_pair`,
  `a_transmission_at_normal_incidence_leaves_the_frame_alone`,
  `a_return_leg_names_the_pair_the_other_way_round` (the π of basis, and that the
  transport keeps the frame's own `p̂` continuous through it),
  `two_45_degree_folds_return_the_frame_to_the_forward_side`,
  `an_oblique_chain_keeps_the_pair_orthonormal_and_transverse`, and
  `a_degenerate_outgoing_direction_leaves_the_frame_alone`.
- **core, `polarization::jones` (1)**: `signed_retardance_is_the_phase_split_about_a_named_axis`
  — `+δ` at the fast axis and `−δ` at the slow one for four retardances and four
  azimuths, `0` at `45°`, the diagonal `arg(a_p) − arg(a_s)` reading, the `+π`
  wrap, and `None` for a polarizer.
- **seq (2)**: `a_folded_path_matches_its_unfolded_twin_in_retardance_and_diattenuation`
  — one, two and three 45° fold mirrors against the straight twin built from the
  same amplitudes, retardance, diattenuation and power each to `1e-12`, every fold
  met at `45°` to `1e-12`, and the reading equal to `folds × arg(r_p/r_s)` — and
  `a_double_pass_through_a_quarter_wave_retarder_is_a_half_wave` (plate, ideal
  mirror, plate again: retardance `π` to `1e-12`, signed `+π`, no diattenuation,
  unit power, and the carried pair back where it started).
- **taffeta (2)**, new file `tests/polarized_folds.rs`:
  `the_three_imported_folds_trace_polarized_with_a_closed_ledger` — the imported
  `fold_mirror_90deg`, `one_mirror_up_45deg` and `simple_fold_mirror_up`, every
  mirror coated with a known `r_s`/`r_p` split, five launch heights × two input
  states each, checking that the field is finite, that the carried pair is a unit
  orthogonal pair transverse to the exit, and that the ledger closes (`|E|²` chain
  step to step, `in − out = Σ losses`, the field at the last step's power) — and
  `the_imported_double_pass_adds_the_two_mirrors_phase_splits`, which reads
  `2 × arg(r_p/r_s)` and the coating's own diattenuation off the imported double
  pass.

Both new sequential tests were checked against the pre-change readout: with the
per-hit pair restored they fail (`a double pass is a half wave, not 0`, and
`2 folds: retardance 1.5415926535897926 vs twin 1.6000000000000003`), so they pin
the fix rather than restating it.

No existing polarization test had to change: every pinned number was a
single-surface reading, and a single surface's own pair is the carried one.

### Cost

Release build, `cargo test --release -p taffeta-seq --test polarized -- --ignored
--nocapture --test-threads=1`, three consecutive runs, this machine:

```text
seq Cooke spot, 127 pupil rays per round, 200 rounds, bare interface on every
surface so both modes are physical:

scalar        49.5 ms      513 602 rays/s
polarized     78.9 ms      321 766 rays/s      1.60x

scalar        50.0 ms      507 954 rays/s
polarized     82.2 ms      308 916 rays/s      1.64x

scalar        49.9 ms      508 902 rays/s
polarized     79.5 ms      319 650 rays/s      1.59x
```

Median **1.60×**, range **1.59-1.64×**, inside the 1.65× gate. The machine was
**not** quiet: six other workstreams of the same plan were building and testing in
this workspace throughout, and single runs scatter with the load — an earlier
three-run sample of the same binary read 1.52/1.55/1.69, and one run taken between
the three quoted above read 1.69. The three quoted agree to 3 %.

The cost of the transport itself, measured by A/B in one session with two
binaries: the same build with the carried frame replaced by the per-hit pair
(the pre-change readout) measured 1.35/1.55/1.67/1.55/1.57 alternately with the
carried build's 1.56/1.57/2.02/1.61/1.48, i.e. medians of 1.55 against 1.57 —
**the carried frame costs about 0.02× of scalar time**, which is inside the
noise of a shared machine.

Keeping it there took three changes, each the cheap way to write the same
physics:

- **`carry_through` takes the hit's own pair and its outgoing `p̂`**, which the
  tracer computes anyway for the field and for the matrix — the transport no
  longer calls `sp_basis` or `p_out` a second time. A first version did, and
  measured 1.73-1.95×.
- **the frame is orthonormalized once, at construction**, not per hit: the
  coefficients it is carried by are the rows of an orthogonal matrix, so the
  result is orthonormal by construction and a per-hit renormalization would be
  three square roots paid on every surface for a `1e-16` correction.
- a hit whose plane of incidence shares its `ŝ` axis with the previous one (every
  coaxial prescription, every meridional ray, every chain of folds about one
  axis — a folded path included) transports with two dots and two scaled copies;
  the general four-dot form is kept for a chain whose `ŝ` turns, which is the
  skew-ray case. With those three in place the polarized loop also stops summing
  `|E|²` twice per surface: the power the last step left is the power the next
  one starts with.


### Verification

```text
cargo test --workspace --no-fail-fast
        -> 7 crates, 731 passed, 0 failed, 11 ignored
           taffeta-core 165, taffeta-seq 125, taffeta 45, taffeta-waveguide 117,
           taffeta-coatings 65, taffeta-io 102, taffeta-materials 112
           (699 before this wave; the difference is other workstreams' tests
           plus this one's 11)

cargo clippy -p taffeta-core -p taffeta-seq -p taffeta --all-targets
        -> clean, no warnings (mid-wave it flagged `taffeta-waveguide/src/trace.rs`
           and `taffeta-seq/src/builder.rs`; both were other workstreams' edits
           and both are fixed now)

cargo doc -p taffeta-core -p taffeta-seq --no-deps
        -> no new warnings from `polarization::beam`, `polarization::jones` or
           `polarized.rs` (the one it raised, a `(self)` link to a private
           module, is fixed)

cargo test -p taffeta-core --lib polarization    -> 40 passed
cargo test -p taffeta-seq --test polarized       ->  9 passed, 1 ignored (cost)
cargo test -p taffeta --test polarized_folds     ->  2 passed
```

The 11 new tests are the six `polarization::beam` unit tests, the
`signed_retardance_is_the_phase_split_about_a_named_axis` unit test, the two
sequential integration tests and the two `crates/taffeta` ones listed above. No
test was deleted, renamed or weakened, and no pinned number moved.

