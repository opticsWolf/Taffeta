# Roof prisms and the pentaprism

Date: 2026-12-14 (first pass, review pass and reweight pass)
Branch: `opticsWolf/roof-penta` (on top of `a754dce`, and of `cc08c4e` for the
review)
Crates: `taffeta-core` (the polarization amplitudes of an ideal mirror),
`taffeta-waveguide` (geometry and tracing), `taffeta-py` (wheel)

## 1. What is now there

### The pentaprism (`PrismSection::pentaprism`, `Pentaprism`)

A five-face section, every working face `face_mm`:

| face | role | what it does |
|---|---|---|
| 0 | `entrance` | the beam enters perpendicular to it |
| 1 | `reflecting_a` | a 45° reflector, mirrored |
| 2 | `truncation` | the flat between the two reflectors |
| 3 | `reflecting_b` | a 45° reflector, mirrored |
| 4 | `exit` | the beam leaves perpendicular to it |

The section angles are 90°, 112.5°, 112.5°, 112.5°, 112.5°, and the truncation
follows from closure: `√2·(1 + sin 22.5° − cos 22.5°)·L = 0.648848·L`. The area is
`L²(1/2 + sin 22.5° + cos 22.5° − √2/4) = 1.453009·L²`. A beam entering face 0
perpendicular meets 3, then 1, and leaves face 4 perpendicular, deviated by 90°.

**Why the deviation is exact and not paraxial.** The two mirror planes meet on a
line in the section's mid-plane at 45°, so their product is a rotation by
`2·45° = 90°` about that line. The exit face is the *entrance face carried by that
same rotation* — which is what the half-turn symmetry of the section's layout
gives — so the refraction the beam undergoes at the exit is the exact inverse of
the one it underwent at the entrance, composed with the rotation. The composite map
is therefore `R(90°)` itself, for every finite direction in the acceptance cone,
not just to first order. A pair of 45° mirrors has the same reflection product but
no faces to cancel the refractions, which is why a pentaprism is the *constant
deviation* prism and a mirror pair is not.

Both reflectors are `WallBehaviour::Mirror` by default: at 22.5° of incidence a beam
inside N-BK7 is far below the 41.2° critical angle, so an uncoated face would pass
the beam through instead of turning it. `Mirror` is the new wall behaviour
(`plate.rs`), an ideal reflector with no coating: it books no loss and its
polarization fallback is `√weight` with the beam's frame carried, i.e. an ideal
mirror.

### The general solid (`solid.rs`)

`Polyhedron` + `PolyhedronBuilder` (+ `HalfSpace`, `from_half_spaces`): a convex
solid of plane facets with

- watertight shared vertices — a corner that two faces name is one `Vec3`, not two
  that agree to round-off;
- every face's local `+z` outward, and its polygon wound counter-clockwise about
  that normal;
- a `WallBehaviour` per face.

`from_half_spaces` builds one by intersecting triplets of planes, so a solid defined
by its facets (which is what a roof is) does not need hand-computed corners.

### Roofing (`roof.rs`)

`RoofPrismBuilder::roof(face, ridge_angle_deg)` replaces one of a prism's
reflectors by two halves meeting at a ridge. The ridge lies in the extrusion's
mid-plane along the *face's edge* direction and stands
`(L/2)·tan(θ/2)` outside the parent plane; the two half-spaces are
`n = cos(θ/2)·n_parent ± sin(θ/2)·ẑ`. The ridge cannot run along the extrusion: that
would put the two roof planes parallel to the legs of the right-angle prism, which
is degenerate — the ridge has to be in the section.

`RoofedFace` names the roles: `entrance`, `exit`, `reflecting`, `truncation`,
`roof_a`, `roof_b`. A roofed prism has whichever of them it actually has — an Amici
roof has no `reflecting` and no `truncation`, and `RoofPrism::surface` returns
`None` for those.

Roofing a face keeps that face's [`WallBehaviour`] for the pair it becomes: a
polished reflector becomes a polished roof — total internal reflection if the angle
allows, which it does for both solids here — and a mirrored one a mirrored roof. The
roof pentaprism therefore has one silvered reflector at 22.5° (where TIR cannot work)
and a polished roof pair at 49.21° (where it does), which is what problem 8 records.

Convenience builders: `amici_roof(leg_mm, length_mm)`, `amici_roof_at(...)` (a
ridge-angle error), `amici_roof_in(material, ambient, ...)`,
`roof_pentaprism(face_mm)`, `roof_pentaprism_in(...)`.

## 2. Validation targets, as measured

Every threshold is `1e-12` unless the row says otherwise. All tests are in
`crates/taffeta-waveguide/tests/{pentaprism,roof_prism,roof_polarization}.rs` and
`crates/taffeta-py/tests/test_roof_pentaprism.py`.

| Target | Test | Threshold | Measured | Status |
|---|---|---|---|---|
| Pentaprism section: five faces, the five angles, area and perimeter that close | `pentaprism::the_section_is_the_five_angled_pentagon_it_claims_to_be` | `1e-12` | exact | PASS |
| Pentaprism roles are the five distinct faces the section orders | `pentaprism::the_roles_are_the_faces_the_section_orders_them_in` | exact | exact | PASS |
| **Pentaprism deviation is `R(90°)` about the mirror-line, 24 directions in and out of the section** | `pentaprism::the_deviation_is_a_quarter_turn_for_every_direction_in_the_cone` | `1e-12` | `≤ 2.9e-16` | PASS |
| Pentaprism direction map is a proper rotation (`det = +1`, `MᵀM = I`) | `pentaprism::the_direction_map_is_a_proper_rotation` | `1e-12` | `≤ 4.4e-16` | PASS |
| A polished (unmirrored) pentaprism leaks the beam at its reflectors | `pentaprism::a_polished_pentaprism_leaks_the_beam_at_its_reflectors` | closed-form Fresnel at 22.5° | matches | PASS |
| Pentaprism ledger closes, mirrored reflectors cost nothing | `pentaprism::the_energy_ledger_closes_for_a_mirrored_pentaprism` | `1e-12` | `≤ 1.1e-16` | PASS |
| A `Mirror` wall is an ideal reflector | `pentaprism::a_mirror_wall_is_an_ideal_reflector` | `1e-12` | exact | PASS |
| **Amici: 90° deviation by two TIRs, 60° of incidence, 18.8° inside the critical angle** | `roof_prism::an_amici_roof_prism_turns_the_beam_ninety_degrees_by_two_tir` | `1e-12` vs the oracle and the half turn | `≤ 1.8e-15` | PASS |
| Roof erects the image where the plain prism inverts it: `det +1` vs `−1` | `roof_prism::the_roof_erects_the_image_where_the_plain_prism_inverts_it`, `the_plain_right_angle_prism_has_determinant_minus_one` | `1e-12` | `≤ 6.7e-16` | PASS |
| Full 3×3 direction map vs the oracle | same two tests | `1e-12` | `≤ 6.7e-16` | PASS |
| **Ridge-angle error `ε`: the two orders part by exactly `n·√2·sin(2ε)`** | `roof_prism::a_ridge_angle_error_separates_the_two_orders_into_two_beams` | `1e-6` rel vs the closed form | `≤ 6.5e-8` rel (`1.000000065`, `0.999999999`, `1.000000016`) | PASS |
| **The two orders part across the section, along `z`, not in it** | same test | `1e-12` | exact | PASS |
| Watertight: every edge on exactly two faces, `V − E + F = 2`, per-solid corner counts | `roof_prism::the_solids_are_watertight_and_euler_closes` | `1e-9` mm shared corners | exact | PASS |
| Volume by the divergence theorem = closed form | `roof_prism::the_amici_volume_by_the_divergence_theorem_is_the_closed_form` | `1e-12` rel | `≤ 3.3e-16` rel | PASS |
| 10⁵ rays from random interior points each meet exactly one face | `roof_prism::a_hundred_thousand_rays_from_inside_each_meet_exactly_one_face` | exactly 1 | exactly 1 | PASS |
| Ledger closes for both roofed solids | `roof_prism::the_energy_ledger_closes_for_both_roof_prisms` | `1e-12` | `≤ 1.1e-16` | PASS |
| **One roof face is the Fresnel retarder at 60°: unit modulus, 139° of phase** | `roof_polarization::a_roof_face_is_the_fresnel_retarder_it_is_made_of` | `1e-12` vs `r_s`, `r_p` | `≤ 1.1e-16` | PASS |
| **The Amici's exit field equals the 3-D Jones oracle's, five states × both roof orders** | `roof_polarization::the_amici_roof_is_the_four_face_jones_chain_the_oracle_walks` | `1e-12` per component | `≤ 1.2e-15` | PASS |
| The output Stokes vector, in the exit face's own pair, matches the oracle's | same test | `1e-12` per parameter | `≤ 8.9e-16` | PASS |
| The composite retardance is the oracle's, and it is a retarder: `72.76°` | same test | `1e-12` | `0` | PASS |
| **The roof pentaprism's roof pair carries the same 3-D chain** | `roof_polarization::the_roof_pentaprisms_roof_pair_is_the_same_jones_chain` | `1e-12` per component and per Stokes parameter | `≤ 1.4e-15` | PASS |
| Roofed chain: no loss in either channel, no diattenuation, `T⁴` out | `roof_polarization::the_amici_roof_is_two_roof_reflections_and_two_windows` | `1e-12` | exact | PASS |
| An uncoated roof leaves a linear image elliptical (`S₃/S₀ = 0.352472`) | `roof_polarization::an_uncoated_roof_leaves_the_image_elliptical` | the oracle's exact value | `0.352472110744` | PASS |
| **A TIR's reported field is the reflected one, transverse and `r_s`, `r_p` times the input** | `polarized::a_total_internal_reflection_reports_the_reflected_field` | `1e-12` | `≤ 1e-16` | PASS |
| **Roof pentaprism: full 3×3 direction map out of the section, both orders, `det = −1`** | `roof_prism::the_roof_pentaprism_keeps_a_quarter_turn_and_three_reflections` | `1e-12` vs the oracle and `R(90°)·S` | `≤ 3.7e-14` | PASS |
| An ideal reflector between two different media is an ideal reflector | `polarization::transfer::tests::an_ideal_mirror_between_two_media_is_an_ideal_mirror` | `1e-12` | `≤ 1e-16` | PASS |
| **A pentaprism's mirror faces keep their own weight under a coating design that varies only the entrance and exit faces (five states, both parts)** | `beam_reweight::a_pentaprisms_mirror_faces_keep_their_weight_under_a_coating_design` | `1e-12` per Stokes parameter vs a full polarized retrace | `3.5e-16` (mirrored), `1.0e-15` (roofed) | PASS |
| A coating design cannot target an uncoated ideal mirror | `beam_reweight::a_coating_design_cannot_target_a_pentaprisms_mirror_faces` | refused by name, entrance and exit still accepted | refused | PASS |
| Wheel: deviation, roles, watertightness, ledger through the binding | `tests/test_roof_pentaprism.py` (7 tests) | as above | as above | PASS |
| Stubs, `mypy --strict`, API reference | `render_api_reference.py`, `mypy --strict` | 188/188 names, 0 errors | `188/188`, 0 errors | PASS |

### The ridge-error numbers, as the test prints them

`ε` is the *dihedral's* departure from 90°, so each face is `ε/2` off 45°. The
closed form is derived, not quoted: the two roof planes meet at `90° + ε`, so the
two reflections compose to a rotation about the ridge by `±(180° + 2ε)`, and the
two ways through the roof are the two signs. The axial beam is at 45° to the
ridge, so `1/√2` of it lies along the ridge and rides through unchanged while the
other `1/√2` is turned by `180° ± 2ε`: the two images part by
`2·(1/√2)·sin 2ε = √2·sin 2ε`, *across* the section. The exit face is met at
normal incidence by the undeviated beam and multiplies a transverse split by `n`.
So the separation is `n·√2·sin(2ε)`, `2√2·n·ε` to first order.

| `ε` | separation | closed form `n·√2·sin(2ε)` | ratio |
|---|---|---|---|
| `1′` (2.9089e-4 rad) | `1.2479564624e-3` | `1.2479563816e-3` | `1.000000065` |
| `10″` (4.8481e-5 rad) | `2.0799274148e-4` | `2.0799274167e-4` | `0.999999999` |
| `30″` (1.4544e-4 rad) | `6.2397822722e-4` | `6.2397821718e-4` | `1.000000016` |

The residual `6.5e-8` at `1′` is the third-order term in `ε` that the small-angle
closed form drops, not a disagreement: the oracle walk agrees with the exact
trace to `1e-12` at every angle. No textbook figure is compared against. A
small-angle roof formula quoted second-hand cannot state its own geometry — which
`ε` it means (the dihedral's or each face's) or which plane it measures the split
in — and a test that pins an unverified ratio is a test that pins the wrong
number. The exact oracle and the derivation above are the claim.

## 3. Problems found, and what was decided

1. **An ideal plane mirror was not expressible.** `WallBehaviour` had `Polished`,
   `Absorbing` and `Coated`, and core documents a coating-free mirror as ideal, but
   `Coated(Refractive)` with `IdealCoating::splitter(1.0)` leaves a zero-weight
   refracted branch and no amplitudes. Added `WallBehaviour::Mirror`: an ideal
   reflector, no loss, frame carried, and the polarization fallback is `√weight`.
   This is what makes a pentaprism (22.5° of incidence, far below the critical
   angle) expressible at all.
2. **The false "roof pentaprism beam order".** The first version of the roof
   pentaprism test asserted the beam meets the roof pair before the flat reflector.
   It does not: for `+z` the order is entrance → reflector → roof A → roof B → exit.
   The test was wrong, not the geometry, and it now asserts the order the trace
   records (and the mirrored order for `−z`).
3. **A direction map measured on three nearly parallel probes is garbage.** The
   first version of the roof-erection test built `B⁻¹C` from three probes all within
   1.1° of the axis, and the map failed its orthonormality assertion for conditioning
   reasons rather than physical ones. Rebuilt on centred differences whose norm
   correction is *exact* for a linear map (`out(±) = (ρ(axis) ± h·ρ(t))/√(1+h²)`),
   which measures the map over the whole cone, not linearised about an axis.
4. **The roof's incidence is 60° for the axial beam only.** With a 1° acceptance
   cone the incidence sweeps 58.3°–61.7°, so asserting 60° to `1e-12` *per trial*
   was a false gate. The exact 60° is now asserted where it is exactly true — from
   the face's direction, `cos 60° = cos 45°·cos 45°` — and the per-ray assertion is
   the TIR margin, which is what the physics guarantees.
5. **The composite *is* a closed form — in the 3-D field, not in a 2×2 of face
   pairs.** The earlier version of this report claimed the composite "is not a
   closed form in the face pairs", and pinned only per-face numbers plus an
   ellipticity bound. That was a statement about a bookkeeping choice. A field is a
   3-vector, and the rule that carries it through a hit — `ŝ = k̂₁ × n̂`,
   `p̂_in = ŝ × k̂₁`, `p̂_out = ŝ × k̂₂` on a transmission and `k̂₂ × ŝ` on a
   reflection, `E' = r_s (E·ŝ) ŝ + r_p (E·p̂_in) p̂_out` — is unambiguous, whatever
   pair the amplitudes were written in. `roof_polarization.rs` now computes the exit
   field twice, once with the tracer and once with an oracle that walks the solid's
   own closed-form planes with vector Snell and Householder reflections and applies
   that rule with Fresnel's amplitudes, and asserts the two **3-vectors** equal
   component by component: `≤ 1.2e-15` over five states and both roof orders, with
   the Stokes vector in the exit face's own pair at `≤ 8.9e-16` and no global phase
   left free. The same for the roof pentaprism's roof pair (`≤ 1.4e-15`). The
   roof's two halves do have antiparallel `ŝ` axes, which is exactly why a pair of
   2×2s in the faces' own pairs does not compose — and why the vector does.
6. **`PolarizedTraceResult::field` and total internal reflection: not a bug.**
   Investigated, as promised. A TIR has no transmitted branch to report — the wave
   outside decays and carries no flux — so a state whose last face is a TIR carries
   the *reflected* field, and the complex `cosθ₂ = iκ` of the evanescent side enters
   only through the two Fresnel phases `r_s`, `r_p`. The new test
   `polarized::a_total_internal_reflection_reports_the_reflected_field` pins it on a
   single TIR face and a detector: the reported field is transverse to the reflected
   direction (`E·k' ≤ 1e-12`), equals `r_s`, `r_p` times the input to `1e-12`, and
   carries the input's flux. The earlier reading was of a *ghost*: in a scene that
   branches, "the last state the tracer resolved" is the last leaf of the
   depth-first walk, which need not be the delivered beam. That is now what the field's
   doc comment says, with a pointer to `DetectorHit::field` and
   `PathRecord::final_field` for the delivered one.
7. **A real bug, found by the oracle: an ideal mirror between two *different* media
   was given a window's amplitudes.** `WallBehaviour::Mirror` is
   `Reflective { branching: false }`, which answers weight `1` at every angle with no
   media to ask; but `taffeta-core`'s `branch_amplitudes` treated its branch as an
   interface branch and normalized Fresnel's `r` at the hit — the reflection of a
   glass-air *window*, 2 % of the power at 22.5° — instead of the mirror's own
   `√weight`. The existing core test could not see it: it used equal indices on both
   sides, where Fresnel's `r = 0` and a zero-power guard returned the ideal answer.
   On the roof pentaprism it delivered `0.0199` of a `0.9578` beam. Fixed in
   `branch_amplitudes` (an uncoated `Reflect` interaction's branch is its own weight;
   a *coated* mirror is still answered by its coating), in its own commit, with
   `polarization::transfer::tests::an_ideal_mirror_between_two_media_is_an_ideal_mirror`.
   `taffeta-waveguide/src/beam/reweight.rs` carried the same equal-index guard and
   was left alone in that commit because it belongs to the M1c estimator's own
   pinned numbers; it is fixed in problem 11 below, which is where its regression
   test lives.
8. **The roof pentaprism's roof pair is polished, not mirrored.** The builder's
   doc comment claimed both the roof pair and the remaining reflector were mirrored;
   the code mirrors only the reflector, and the Python test pins the roof pair as
   `total_internal_reflection`. The code is right — 49.21° is 8° inside the critical
   angle, so the pair reflects losslessly by TIR, with the retardance that carries —
   and the doc comment and the polarization fixture now say so. The out-of-plane
   direction map (below) is measured over both orders with the roof pair as built.
9. **The roof pentaprism's `det = −1` was untested out of plane.** The earlier test
   drew only in-section directions, where `diag(1, 1, −1)` is the identity, so the
   very thing the roof exists for was not exercised. The test now measures the full
   3×3 map with centred differences at `±1.15°` off axis (its `z` column out of the
   section, its `x` column in it), plus four probes slanted 1° in the section *and*
   1° across it: `|map − oracle| ≤ 3.7e-14`, `det = −1` to `4e-14`,
   `|MᵀM − I| ≤ 6.8e-14`, and the map equals `R(90°)·S` — the pentaprism's quarter
   turn composed with the roof's flip of the section — for both roof orders.
10. **The stub was narrower than the binding, and `mypy --strict` said so.** The
    binding's `with_scene` has accepted a `Pentaprism` and a `RoofPrism` since
    `cc08c4e`, but the stub declared `Plate | Cascade | FacetArray | Prism`
    everywhere, so the new Python tests typed as `object` and `int | None`. The
    stub now names all six scene owners, and the roofed fixtures refuse a `None`
    role in a local helper instead of threading an optional through a test. This is
    what the gate's `mypy --strict` clean now means; the API reference's name count
    is unchanged at 188, because widening a union adds no names.
11. **The estimator carried the same window-for-a-mirror bug, and it could not be
    noticed.** `taffeta-waveguide/src/beam/reweight.rs` answers each interface query
    with Fresnel's pair unless a coating is active, and an uncoated `Reflect` query
    only had the equal-index special case — the one hit where Fresnel happens to say
    `r = 0`. `WallBehaviour::Mirror` is new on this branch, so from the merge
    onwards any pentaprism or roof scene can be fed to `PolarizedReweightTable`, and
    the mirror's branch would take a *window's* amplitudes (`|r_s|² = 7.0 %`,
    `|r_p|² = 2.1 %` of the power at 22.5° in N-BK7) instead of its own `√weight`.
    The rule is now the one `branch_amplitudes` follows — an uncoated `Reflect`
    interaction's branch is its own weight, with no interface phase — and every
    other query is untouched, so the M1c tests and their pinned numbers are
    bit-for-bit what they were.
    `beam_reweight::a_pentaprisms_mirror_faces_keep_their_weight_under_a_coating_design`
    pins it: a polarized table on the mirrored pentaprism (two ideal mirrors) and on
    the roof pentaprism (one), a design that varies only the entrance and exit
    coatings, matched against a **full polarized retrace** of the same part to
    `1e-12` for s, p, +45°, circular and unpolarized input — `3.5e-16` and `1.0e-15`
    measured. Before the fix that comparison was out by `1.0` in the worst cell, and
    the delivered map came out `2.6e-4` of the retrace's on the mirrored part
    (`2.4e3` low: two ideal mirrors each given a window's reflection) and `2.7e-2`
    on the roofed one.
    The table now also **refuses** a design that targets an uncoated ideal mirror
    (`a_coating_design_cannot_target_a_pentaprisms_mirror_faces`): `Reflective` asks
    no medium and reads no stack, so there is nothing there for a design to replace
    and a stack invented for it would not be the scene's — the table's answer would
    have no retrace to be checked against. Give the face a stack first
    (`WallBehaviour::Coated`) and it is an ordinary coating slot.

## 4. Limitations, stated rather than hidden

- **Ridge-edge diffraction is out of scope.** The ridge is a line; light that
  diffracts off it is not what a plane-facet solid models. A real roof's on-axis
  PSF carries a bright diffraction spike from it, which nothing here predicts.
- **Convex solids only.** `from_half_spaces` intersects half-spaces, so a solid
  that needs a concave facet (a step, a groove) is not buildable with it. Every
  classical prism is convex, and so is every roof.
- **A roof's direction map is a half turn, so out of the section plane it is not a
  pure rotation of the beam's transverse frame.** The Amici's deviation is exactly
  90° for a beam in the section plane and `acos(2(k·ê)² − 1)` out of it; the report
  and the tests state the closed form rather than claiming "90° everywhere".
- **An uncoated roof is a strong retarder** (139° per face at 60° in N-BK7, and
  `72.761227°` of net retardance for the Amici's chain, measured against the oracle
  in both roof orders with zero diattenuation). A roof that must preserve the
  polarization of its image needs P-coatings; the tests pin the *magnitude* of the
  problem and the exact field, not a coating design that fixes it.
- **Thin-film roofs are not built here.** A coated roof's amplitudes come from
  `taffeta-coatings` through the existing `WallBehaviour::Coated`; nothing in this
  branch binds a P-coating stack to a roof face automatically.
- **An uncoated `WallBehaviour::Mirror` face is not a design variable.** An ideal
  reflector's `R = 1` is its interaction's, not a stack's, so `PolarizedReweightTable`
  refuses a `CoatingDesign` that targets one (problem 11). A face that carries a
  stack — `WallBehaviour::Coated` — is an ordinary target, and that is where a
  partial mirror's reflectivity comes from.
- **The roof pentaprism is a mixed part as built**: one mirrored reflector at 22.5°
  and a polished roof pair at 49.21°. The models are the honest ones for each face
  (silver where TIR cannot work, TIR where it can), but a real part would be coated
  uniformly; nothing here decides how such a part is made.

## 5. Gate, as run on this branch

- `cargo fmt --all` then `cargo fmt --all -- --check` — clean
- `cargo test --workspace` — 106 test binaries, every test passing (including the
  three new files, this review's five additions and the reweight pass's two)
- `cargo clippy --workspace --all-targets -- -D warnings` — clean
- `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` — clean
- `cargo check -p taffeta-py` — clean
- the abi3 wheel (`taffeta-0.2.0-cp310-abi3-win_amd64.whl`, release),
  `pytest crates/taffeta-py/tests` (**129 passed**), `mypy --strict` (**clean on 18
  files**, which needed the stub fix in problem 10), `render_api_reference.py`
  (**188 exported names, 188 stub definitions**)

Commits, in order: the ideal-mirror amplitude fix in `taffeta-core` (own commit,
with its test), then the review's tests, fixtures, stubs and documentation, then the
estimator's own mirror guard (own commit, with its two regression tests and this
report's row and problem 11).
