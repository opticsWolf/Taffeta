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
  retardance per pupil sample;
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

**A folded path's readout pair carries a π.** A matrix accumulated over `N`
reflections is read back between the first hit's `(ŝ, p̂_in)` and the last hit's
`(ŝ, p̂_out)`. The convention carries `p̂` unflipped through *one* hit, so the pair
comes back with its `p̂` axis reversed after an **even** number of reflections —
`p̂_out(k) = k̂_out × ŝ` and `p̂_in(k+1) = ŝ × k̂_out` — which adds one π of *basis*
and not of light to the reported retardance. `a_slab_accumulates_the_tir_phase_once_per_bounce`
states that explicitly, checks the analytic value for `N = 1…6` and 15, and checks
the single-bounce number against `arg(r_p/r_s)` written out by hand. The light is
not affected: the power is `1` at every bounce, and the *s* channel's own sign
flips along with it.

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

- **Retardance is a magnitude in `[0, π]`.** The sign is the eigenpolarization's,
  and no ordering of a 2×2's eigenvalues settles it; a report that needs a signed
  retardance should read the amplitudes (`arg(r_p/r_s)`) or add an axis-aware
  accessor on top of `from_prt`.
- **The π of the readout pair** of a folded path (§4) is stated and tested, not
  folded away. A caller who wants "the retardance of the light" through a folded
  system should project with a pair they track themselves, or use one bounce at a
  time; a coordinate-break matrix in the accumulator would be the systematic fix
  and is not in yet.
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
