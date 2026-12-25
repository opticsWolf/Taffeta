# Coating side on facets, mirrors and faces; `CascadeBuilder` onto `FacetArrayBuilder`; the in-coupler as a part

Date: 2026-12-17
Branch: `opticsWolf/coating-side`: `274d533` (coating side on facets and faces),
`338d441` (`CascadeBuilder` onto `FacetArrayBuilder`), `e51a169` (**the
in-coupling prism out of `FacetArrayBuilder`**, §5 and the rerun in §4),
`b4dba88` (**the navette convention and its two checks**, §1's "same rule in
navette's own words" and §3), `c330281` (the Python suite, run for the first
time, §7), `c935050` (the doc gate's private links, §6), and the two commits
this revision adds: **the interface's media the right way round** (§6) and **a
rim's coating side** (§8).
Crates: `taffeta-core` (`src/coating.rs`), `taffeta-waveguide`
(`src/plate.rs`, `src/coupler.rs`, `src/scene.rs`), `taffeta-py`
(`src/coatings.rs`, `src/facets.rs`, `src/waveguide.rs`)

Machine: AMD Ryzen 9 5950X (16 cores / 32 threads), Windows 11,
`rustc 1.100.0`, release build, default `target-cpu`.

## 1. The convention, stated once

A surface's local `+z` is the axis its frame's third column gives. A `Coating`
calls the surface's **front** its local `−z` side — the side a ray travelling
along local `+z` arrives from — and that is what `Hit::front_face` means:
`make_hit` sets it from `ray.direction · geometric_normal < 0`, and the
geometric normal points toward local `−z` for every graph surface
(`geometry/mod.rs:144`, `Hit::front_face` in `types.rs:133`).

A layer stack is **listed first layer first** from the front, so a ray meeting
the stack from the back sees the films in reversed order, and
`Coating::response(..., front = false)` is the answer for that ray.

Three consequences, which are what this work is about:

| surface | local `+z` | its front (`−z`) side | a beam arriving from the side `+z` points to meets |
|---|---|---|---|
| a facet | `FacetSpec::normal` | the side the normal points *away* from | the **back** |
| a cascade mirror | `Frame::from_tilts_deg(..).axis()` | likewise | the **back** |
| a slab's bottom face | global `+z` | the **ambient** side | the plate |
| a slab's top face | global `+z` | the **plate** side | the ambient |

So the one arrangement that reads backwards is a face: the two large faces share
a local `+z`, hence a front, and their fronts are opposite media. That is why
`coat_faces` — one stack on both faces — is right on the bottom face and read
reversed from the top face's own front, and why a stack that must be listed
*from the ambient side* needs a reversal on the top face.

`FacetSpec`'s documentation said the opposite (`"the coating's front points this
way"`, i.e. that the normal's own side is the front) and it is now corrected in
place, with the rule above stated once. Nothing caught the error because every
existing fixture is side-symmetric: a single SiO2 film between equal media
reflects the same from either side, so a flipped `front` changes no number.
Section 3 is the tests that can tell.

### The same rule in navette's own words

`taffeta-core`'s module docs now carry the S-matrix statement as well, in the
same place and for the same reason — once, so that no surface, builder or report
restates it:

- Navette lists layers from the incident medium toward the exit **along its own
  `+z`**, so a structure's ports are (ambient, exit) and a query answers from the
  port the ray came in on: **front incidence is `S11`/`S21`, back incidence is
  `S22`/`S12`** of the *same* matrix, with the two media swapped.
- taffeta-core's `front` is a ray travelling along local `+z` and arriving from
  local `−z`, which is the same axis and the same direction as navette's. A stack
  on a surface is therefore listed from the medium on the local `−z` side.
- On a slab the axis is fixed: the bottom face's local `+z` is **air → glass**,
  the top face's is **glass → air**.

Two traps make a test on this easy to write wrongly, and §3's fixtures meet both:

1. **The angle.** `cos_i` is the cosine *in the incidence medium*. The same
   physical path reversed enters glass at `cos θ = 0.978` when it left the air at
   `0.95`, so comparing two sides at one `cos_i` compares two different rays.
   Even a bare Fresnel interface then looks non-reciprocal: `T = 0.959821` from
   air against `0.958890` from glass at `cos_i = 0.95`, and `R = 0.040179`
   against `0.041110`. At the conjugate angle both agree to round-off.
2. **The field.** `t_f` and `t_b` are ratios to the *incident* field, so with
   `n_in ≠ n_out` they cannot be equal: `|t_f|² = 0.486572` against
   `|t_b|² = 1.218769` at `cos_i = 0.95` on the §3 stack. Only powers are equal,
   and only because the `Re(n cos θ)` factor differs by exactly that ratio
   (`1.544358` against `0.620021`). So a test compares powers, and checks that
   the amplitudes reconcile with them through the flux factor.

The audit the plan update asked for — does `taffeta-coatings` evaluate
`front = false` as the back port for stacks and for the table? — came out **clean,
nothing to fix**: `LayerStack::to_navette(front = false, ..)` emits the films in
reversed order between the incident half-space the caller supplied and the exit
one (`src/stack.rs:319`), which *is* `S22`/`S12` with the media swapped, and
`CoatingLut` keeps `side` 0/1 per port, solving side 0 as `n_front → n_back` and
side 1 as `n_back → n_front` (`src/lut.rs:768`). §3's new tests pin it for the
exact solve and for the table separately.

## 2. What changed

### `taffeta-core` — `CoatingSide`, `Reversed`

```rust
pub enum CoatingSide {
    Front,                    // the surface's own front, nothing reversed
    Back,                     // the surface's own back: listed from behind
    FacingDirection(Vec3),    // the side a ray travelling along v arrives from
}
```

- `FacingDirection(v)` is the `−v` side, by definition ("the side a ray
  travelling along `v` arrives from"). For a surface whose local `+z` is `n`,
  `FacingDirection(n)` is therefore `Front` and `FacingDirection(−n)` is `Back`; a
  `v` lying in the surface names neither side and resolves to `Front`.
  `is_reversed(normal)` is the resolution, `orient(coating, normal)` applies it,
  and `flipped()` is the same side seen from the other face.
- `Reversed(Arc<dyn Coating>)` flips `front` in **all four** doors —
  `response`, `amplitudes`, `try_response`, `answer` — and passes
  `is_bare_fresnel` and `name` through, so a report still names the stack and a
  bare interface stays a bare interface. The amplitudes need nothing more than the
  flag: they are ratios along the ray's own direction.
- `orient` returns the coating **itself** (same `Arc`, no wrapper) when the sides
  agree, so `Front` costs what it cost before, and geometry is never flipped to
  change a side.

### `taffeta-waveguide` — facets, rows, faces, mirrors

- `FacetSpec` and `FacetRow` carry `side: CoatingSide` with `with_side(...)`,
  defaulting to `Front` (the coating installed unwrapped, so every existing
  number is unchanged). `FacetSpec::surface` resolves it against the frame it
  builds, via `CoatingSide::orient(.., frame.axis())`.
- `FaceCoating` (crate-private) holds the two faces' stacks already oriented, and
  every builder that has faces uses it: `SlabBuilder`, `FacetArrayBuilder`,
  `CascadeBuilder`. `coat_faces` is unchanged in meaning and is now documented
  exactly: one stack, each face from **its own** front. New:
  - `coat_bottom(stack)` — listed **from the ambient side**; the bottom face's
    front already is the ambient side, so nothing is wrapped.
  - `coat_top(stack)` — listed **from the ambient side**; installed behind
    `Reversed`, because the top face's front is the plate's inside.
  Each call sets one face, so a later call replaces that face's stack.
- `MirrorSpec` gains the same `side` (default `Front`), and
  `MirrorSpec::to_facet()` converts centre, half-sizes and Euler tilts into a
  `FacetSpec` (normal = the frame's local `+z`, in-plane axis = its local `+x`,
  `half_width_mm` → `half_span_mm`, `half_height_mm` → `half_length_mm`).
- `CascadeBuilder::build` is now a `FacetArrayBuilder` with two of that builder's
  defaults overridden — no rim unless `.walls(..)`, and no in-coupler (the array
  builder has none either, since commit 3) — plus `facet_label: "mirror"` so the
  names stay `name.mirror<i>`. `Cascade` keeps its
  fields and ids: `bottom`, `top`, `mirrors` (= the array's facets), and `walls`
  flattened from the array's `[Option<usize>; 4]` (a cascade has no coupler, so
  every wall it asked for is there, in `Edge::ALL` order).

Nothing about the public API of `CascadeBuilder`/`Cascade`/`MirrorSpec` changed
except the two additions (`MirrorSpec::side`, and the three coat methods now
including `coat_top`/`coat_bottom`): same fields, same surface ids, same order,
same names. No code outside `plate.rs` used a `MirrorSpec` struct literal, so
adding a field breaks nobody.

### `taffeta-py`

`CoatingSide` (`front()`, `back()`, `facing(direction)`, `flipped()`, `repr`);
`side=` and `.with_side(..)`/`.side` on `FacetSpec`, `FacetRow` and `MirrorSpec`;
`coat_bottom`/`coat_top` on `SlabBuilder`, `FacetArrayBuilder` and
`CascadeBuilder` (all three already had `coat_faces`). `CoatingSide` is exported
from `taffeta/__init__.py`.

### `taffeta-waveguide` — the in-coupler, out of the builder (commit 3)

`CouplingFace` and `FacetArrayBuilder::coupler(..)` are gone; the prism is a part
of its own in a new module, `crates/taffeta-waveguide/src/coupler.rs`:

- **`GuidedBeam`** — `Momentum(n sin θ)` or `Angle(θ)`, with `sine(plate_index)`
  and `momentum(plate_index)`; the two forms are the same family and give the
  same launch (§3 checks it to `1e-15`).
- **`IncouplingPrism::at_face(edge, prism_material, guided, tilt_deg,
  wavelength_nm)`** — a description of the part: `edge`, `prism`, `guided`,
  `tilt_deg`, `wavelength_nm`, `outward()`, and **`launch(plate_index) -> Launch
  { input, guided }`**, the derivation moved verbatim off the builder: the guided
  direction from the momentum, then the prism direction by Snell through the
  wedge-tilted interface, with the same two `InvalidParameter` messages.
- **`Coupler`** — a `#[non_exhaustive]` enum with one variant (`Prism`) and
  `From<IncouplingPrism>`, so `FacetArray::attach` takes anything convertible and
  the next coupler (a grating as a part, a butt-coupled fibre) does not change
  every call site.
- **`FacetArray::attach(coupler)`** — the one call that puts the part on a built
  plate. It resolves the plate's index at the coupler's wavelength, takes the
  launch, builds the interface, and either **replaces** the wall standing on that
  edge or fills the slot left by `EdgeWalls::open_edge`. The face keeps the wall's
  surface id, so the scene's length does not move and every recorded id still
  names the same place. The launch lands in `input_direction` /
  `guided_direction`. A second coupler is refused: a plate has one way in.
- **`EdgeWalls::open_edge(edge)`** and **`edge_is_open(edge)`** — a rim with a
  hole where a part goes on. `is_open()` keeps its old meaning (*all four* edges
  open); `gap()` is the crate-internal "some but not all", and `SlabBuilder` /
  `CascadeBuilder`, whose walls are a flat `Vec` in `Edge::ALL` order, refuse it
  with the edge named rather than renumbering silently.
- **`Scene::replace(id, surface)`** — the primitive `attach` is built on: same
  length, same ids, drops the cached hierarchy the way `Scene::push` does.
- **One interface, not two.** The prism contributes *one* refractive surface,
  prism on one side and plate on the other, standing in the end face. The
  replacement (rather than a second coincident face) is what keeps a launch ray
  from seeing a double hit or a gap, and §3's `tests/coupler.rs` checks it on a
  5 × 5 grid. Which of the two media the surface calls its front was wrong for
  one commit; §6 is the fix and every number it moved.

Migration, in this commit, of every caller: `tests/{beam,beam_reweight,
control_variates,differentials,facet_array,irradiance_tubes,weight_window}.rs`
and `viewer/taffeta-view/src/presets.rs`. The old builder pushed the coupling
face at id `2 + facets` and then three walls, the new one pushes four walls and
replaces the first, so **ids, order, names and frames are unchanged** — §4 shows
the two builds printing the same fingerprint. In the binding
(`crates/taffeta-py/src/facets.rs`) `CouplingFace` and `.coupler(..)` are replaced
by `GuidedBeam`, `IncouplingPrism` and `FacetArray.attach(..)`, with
`EdgeWalls.open_edge(..)`/`edge_is_open(..)` beside them; `examples/` and `tests/`
there are migrated in the same commit, `_taffeta.pyi` and `CHANGELOG.md` updated,
and the renamed pair is listed under `#### Removed` with the two-line migration.

## 3. Tests

`crates/taffeta-waveguide/tests/coating_side.rs` — twelve tests, all built on one
asymmetric, absorbing stack (SiO2 k = 0.03 / TiO2 / SiO2, written air first), whose
two sides differ in `R` by 0.030–0.048 over `cos θ = 1 … 0.5` while `T` agrees to
`1.2e-15` (the test asserts `1e-12`). Each test traces a builder's own scene and compares the bookkeeping with
the coating evaluated **directly** at the flag the geometry says to pass.

| test | what it pins |
|---|---|
| `an_asymmetric_lossy_stack_reflects_differently_from_each_side_and_transmits_alike` | the premise: `R` front ≠ back by > 0.02, `T` equal to 1e-12, `R + T < 1` from both sides |
| `a_facet_asks_its_stack_from_the_side_the_beam_arrives_from` | a facet's traced `delivered` = the stack's `R` and `escaped` = its `T` at `front = true`; with `Back`, at `front = false` |
| `a_facet_row_carries_its_side_to_every_facet` | a row's side reaches every facet; the two-facet eye reads `R + T·R` |
| `a_cascade_mirror_asks_its_stack_from_the_side_the_beam_arrives_from` | the mirror's flag comes from its tilted normal; `Back` and both `FacingDirection`s agree with `Front`/`Back` bit for bit |
| `facing_direction_matches_front_and_back_bit_for_bit` | `FacingDirection(normal)` ≡ `Front` and `FacingDirection(−normal)` ≡ `Back`, compared bit for bit in every ledger bucket and every hit |
| `the_faces_list_their_stack_from_the_ambient_side` | `coat_top`/`coat_bottom` at normal incidence: `delivered`/`escaped` = the stack's `T`/`R` at the flag the face's front implies; `coat_faces` still reads the raw stack on the top face; the facet array's faces are bit-identical to the slab's |
| `the_cascade_forwards_its_face_coatings` | the cascade's three coat methods answer with the slab's numbers |
| `a_polarized_trace_reads_the_same_side` | the fused door's amplitudes flip too: the s and p states deliver `rs` and `rp` from both sides, and the scalar trace the `(rs+rp)/2` average |
| `a_facet_specs_side_defaults_to_leaving_the_coating_alone` | `Front` hands back the same `Arc`, so the default is bit-identical to before |
| `a_slab_face_with_different_media_transmits_alike_and_reflects_differently` | **the differing-media case**, `air \| stack \| glass`: power `T` equal from the two sides (at each side's own conjugate angle) to 1e-12 with `R + T < 1`; `R` differs by 0.055 at normal incidence and never less than 0.02; the field `|t|²` differs by > 0.1 and the two flux factors by > 0.1, and each side's `Re(n cos θ)·|t|²` is the power that agrees. The slab's own top face is then checked end to end: a ray from the ambient lands on the face's **back**, `media(..)` gives `(air, glass)`, and the hit's four amplitudes equal Navette's own back port bit for bit |
| `a_back_side_hit_is_navettes_back_port_for_the_exact_coating_and_the_lut` | the same equivalence for the wrapped `Reversed` coating of a `coat_top` face (bit for bit) **and for `CoatingLut`**: at four off-node cosines and three off-node wavelengths the table's side 1 answers within the error it states for itself — 1.1e-4 against 2.6e-3 of amplitude, 2.2e-5 against 5.2e-3 of power — with `fallbacks() == 0`, so the table answered and nothing fell back to a solve |

`crates/taffeta-waveguide/src/plate.rs` unit test
`a_mirror_becomes_the_facet_its_tilts_describe`: for six tilts, including
`(0, 45, 0)` and two-axis and gimbal-lock cases, the facet's rebuilt frame equals
`Frame::from_tilts_deg(..)` to `< 1e-15`, and for the cascade's own single tilt
about `y` it equals it **bit for bit**.

Mutation checks (run, then reverted): making `CoatingSide::Back` resolve to
`Front` fails 5 of the then-nine tests; making `Reversed::response` pass `front`
through unflipped fails 6.

`crates/taffeta-waveguide/tests/coupler.rs` — nine tests and one ignored, on the
part itself (commit 3):

| test | what it pins |
|---|---|
| `the_interface_takes_the_wall_s_slot_and_the_scene_keeps_its_length` | the face takes the −x wall's id, the scene keeps its length, the other three walls keep theirs, and the surface really is prism on one side and plate on the other (front `1.75`, back `1.70`; pre-swap this read `1.70`, `1.75`, see §6) |
| `a_launch_ray_meets_the_interface_once_with_no_twin_behind_it` | **one surface in the end face** (counted by frame origin and axis), and on a 5 × 5 grid every launch ray's first hit is that surface with the next one a face or a facet — no double hit, no gap |
| `a_traced_launch_crosses_the_interface_once_and_keeps_its_ledger` | nine traced rays: first interaction is the interface, no two interface hits at one point, ledger closes to 1e-12, and the beam reaches the eye |
| `an_open_edge_takes_the_interface_into_its_hole` | `open_edge` leaves three walls; `attach` then *pushes* (fills the hole) rather than replacing |
| `a_plate_has_one_way_in` | a second `attach` is refused with the reason in the message |
| `a_slab_and_a_cascade_refuse_a_rim_with_a_hole_in_it` | both flat-list builders refuse a partly open rim and name the edge (`minus_x`, `plus_y`) |
| `the_launch_is_the_maths_the_coupling_face_used` | the old `coupler_surface` expressions recomputed here: 24 (momentum × tilt) cells compared **bit for bit**, the impossible ones refused by both sides, and the two refusals' messages unchanged |
| `the_angle_and_the_momentum_are_the_same_beam` | `GuidedBeam::Momentum(m)` ≡ `Angle(asin(m/n))` to `1e-15` |
| `the_interface_follows_the_edge_it_is_put_on` | all four edges: the guided beam runs into the plate along that edge's inward normal, the launch arrives at the face, `outward()` is the edge's own |
| `the_interface_refracts_the_launch_onto_the_guided_beam` | the design momentum survives the interface: 1.40 to two ulps over five launch rays (§6). It was `#[ignore]`d and failing until the media were swapped |

`crates/taffeta-py/tests/test_coating_side.py` — the binding's names, the
`ValueError` for a degenerate `facing` direction, `side=`/`with_side` round trips
on all three specs, the three builders' coat methods, and the asymmetric
`Coating.sample` premise. It is run in §7.

## 4. Zero regression on the cascade

The 40-mirror cascade of `tests/beam.rs` (`4 mm` pitch, 45° mirrors, absorbing
rim, a detector above the top face) was fingerprinted by a throwaway example that
printed, for every surface, its name, role, the two materials, the frame's origin
and rotation as a folded bit pattern, its aperture and its coating's name, and
then a deterministic trace of one ray (every ledger bucket as bits, every detector
hit, every recorded path weight) and a `BeamTracer` field trace of a 4 × 4 pupil
(`beams_traced`, `split`, `culled`, `interactions`, `delivered` and the whole
detector-beam polygon set, folded).

The example was built twice from the same tree — before the change and after it —
and the two outputs are **identical to the character** apart from the timing line:

- 47 surfaces, same ids, same order, same names (`cascade.bottom`,
  `cascade.top`, `cascade.mirror0…39`, `cascade.edge.*`), same roles, same media,
  same apertures, same coating names;
- every frame's origin and rotation **bit for bit** (the 45° tilt rebuilds the
  same `Frame` through the quaternion round trip, which the unit test above
  asserts);
- the scalar trace: `delivered 0.00150230124989143`, `absorbed 2e-19`,
  `edge 0.99849769875010830`, cutoff and escaped exactly zero, 83 interactions,
  one detector hit, one path of 42 steps — all as bits;
- the beam trace: 85 beams traced, 46 split, 4 culled, 91 interactions, 3
  detector beams, `delivered 0.21550611801626179`, and the same folded polygon
  signature `0x4d62ba432b93f878`.

The BVH is therefore the same tree: it is built from the same surfaces in the same
order with the same apertures and frames, so the same bounds.

### The benchmark

`BeamTracer::trace_field` on that scene, release, median of 7 timed runs per
invocation, 16 invocations of each binary interleaved (before, after, before,
after …) on an idle machine:

| | median (ms) | mean (ms) | sd (ms) | min | max |
|---|---|---|---|---|---|
| before | 0.9120 | 0.9154 | 0.0404 | 0.8740 | 1.0380 |
| after | 0.9105 | 0.9147 | 0.0374 | 0.8560 | 1.0060 |

Median ratio after/before = **0.998**; the paired difference is
**−0.0007 ± 0.0158 ms** (mean ± standard error over 16 pairs). Within noise, and
expected to be: the traced path is the same code — a `Reflective` surface with a
coating each, in the same slots — and the whole conversion happens at build time.

An earlier, un-interleaved comparison (five medians each, arranged as all the
"before" runs then all the "after" runs) showed a 4 % rise that the interleaved
runs do not reproduce; it was machine drift, not the change.
### The same check, rerun for the extraction (commit 3)

The extraction was checked the same way, from a fresh probe built in a worktree at
the parent commit (`01d8b3f`) and in this tree, and the two outputs are **identical
to the character** apart from the timing line:

- 47 surfaces, same ids, names, roles, media, apertures, coating names, and every
  frame's origin and rotation bit for bit;
- the scalar trace of a ray fired straight down from `z = 1 mm`: `delivered
  0.00150230124989143`, `absorbed 1.99e-16`, `edge 0.998497698750108`, cutoff and
  escaped exactly zero, 82 interactions, one detector hit (`surface 46`), one path
  of 41 steps, path fold `0xe48ee1287134dac0` — all as bits;
- the beam trace of a 2 × 2 mm launch polygon: 83 beams traced, 41 split, 0 culled,
  84 interactions, depth 42, `delivered 0.293955506214636`,
  `edge 0.706044493785360`, `escaped 4.06e-15`, 2 detector beams, folded polygon
  signature `0x9354e9b15e8642fd`.

(The counts differ from the table above because that probe used a slightly
different launch polygon; the comparison is between the two *builds*, which see the
same probe.)

A second probe covered the family the commit actually moves — the 8-facet
reflective array with its in-coupling prism, 14 surfaces — built at `01d8b3f` with
`FacetArrayBuilder::coupler(CouplingFace { .. })` against this tree's `.build()`
then `.attach(IncouplingPrism::at_face(..))`: **identical to the character**. Same
14 surfaces in the same order, same frames and apertures, the coupler at id `10`
in both, `walls = [None, 11, 12, 13]` in both, the launch directions and the
guided angle equal as bit patterns, a 16-ray launch bundle's path fold and
delivered energy equal (`0xb57b620b59273551`, `0x3fc54a91811f7ce6`), and the same
ledger imbalance. The migration therefore preserves the numbers of every existing
facet-array test, as the plan asked.

### The benchmark, rerun for the extraction

`BeamTracer::trace_field` on the cascade, release, median of 7 timed runs per
invocation, 16 invocations of each binary interleaved:

| | median (ms) | mean (ms) | sd (ms) | min | max |
|---|---|---|---|---|---|
| `01d8b3f` | 0.9432 | 0.9360 | 0.0272 | 0.8693 | 0.9689 |
| this tree | 0.9327 | 0.9317 | 0.0318 | 0.8727 | 0.9942 |

Median ratio after/before = **0.989**; the paired difference is
**−0.0043 ± 0.0111 ms** (mean ± standard error over 16 pairs). Within noise, as it
must be: the cascade never had a coupler, and the extraction changes no traced code
path.

## 5. The in-coupler as a part of its own

*(`crates/taffeta-waveguide/src/coupler.rs`, the tests in `tests/coupler.rs`, and
the API described in §2.)*

Why it is a part and not a builder option — the plan update's reasons, and what
they came to:

- **A part knows its edge, its material and its target.**
  `IncouplingPrism::at_face` says which edge it goes on, and `launch(plate_index)`
  is the whole of the launch-angle derivation, pure and scene-free, so a design can
  ask where it points before anything is built. The builder no longer has a
  `coupler` field, a `coupler_surface` method, or an `edge == MinusX` special case
  in its wall loop.
- **One interface.** `attach` replaces the wall (or fills the hole an
  `EdgeWalls::open_edge` left) instead of adding a face beside it.
  `tests/coupler.rs` checks the consequence the plan named: on a 5 × 5 grid over
  the end face the **first** hit is the interface, exactly one surface stands in
  that plane, no second hit lands on the same point, and the ray that steps through
  meets a face or a facet. A 9-ray traced launch bundle crosses the interface once
  per path and closes its ledger to 1e-12.
- **The ids do not move.** The face takes the replaced wall's id, so the scene keeps
  its length and the ids other things recorded still name the same place; §4's
  facet probe shows the migrated build answering the old ids exactly.
- **Room for the next one.** `Coupler` is a `#[non_exhaustive]` enum with one
  variant and `From<IncouplingPrism>`; `attach` takes `impl Into<Coupler>`.
- **The launch maths, moved not rewritten.** `IncouplingPrism::launch` is the old
  `coupler_surface` body: the momentum's sine, the guided direction, then Snell
  through the wedge-tilted interface, with the same two `InvalidParameter`
  messages. `tests/coupler.rs` recomputes the old expressions and compares all 24
  cells of a (momentum × tilt) grid **bit for bit** — 20 of them succeed on both
  sides, and the 4 that cannot (a momentum of `1.749` is past what a `1.70` prism
  can carry, and a 30° wedge pushes two more cells past the face's own critical
  angle) are refused by both as a parameter error. `Momentum(m)` and
  `Angle(asin(m/n))` give the same launch to `1e-15`, and a prism on each of the
  four edges mirrors the launch the way `Edge::outward` says it should.
- **A rim with a hole.** `EdgeWalls::open_edge` + `edge_is_open`, with `is_open()`
  still meaning "no walls at all"; `SlabBuilder` and `CascadeBuilder` refuse a
  partly open rim (their walls are a flat `Vec` in `Edge::ALL` order) and name the
  open edge — also checked.

## 6. The prism interface's media, fixed: the guided beam arrives at 1.40

The defect the last revision of this report described is **fixed**, in one swap of
two `Arc`s. It was inherited: `IncouplingPrism::surface` framed the interface with
`Frame::looking_along(origin, outward)`, so its local `+z` is the edge's outward
normal and its **front** — local `−z`, the side `Hit::front_face` is true for and
the side a `Coating` calls the front — is the plate's inside. The face was then
built `SceneSurface::new(surface, prism, plate)`: the prism on the front, i.e. on
the *inside* of the plate. The old `FacetArrayBuilder::coupler_surface` did the
same, and it had been that way since `d1f754b` on `main`. The fix is one line,
`SceneSurface::new(surface, view.plate_material.clone(), self.prism.clone())`:
plate on the front, prism on the back, which is the geometry the part is.

What it cost, and what it costs no longer: a launch ray inside the prism arrives
on the face's **back**, so the tracer takes
`media(front_face = false) = (prism, plate)` and refracts `n1 = 1.70, n2 = 1.75`
— the inverse of the map `IncouplingPrism::launch` was built from — and the ray
inside the plate is the design's guided beam. With the two media swapped the
interface took a launch ray for one arriving from the plate, composed the
refraction with itself instead of undoing it, and a `n sin θ = 1.40` design
arrived at **1.3507252762758684** (50.56° against 53.13°), so a facet was no
longer met at the tilt that out-couples it.

`tests/coupler.rs::the_interface_refracts_the_launch_onto_the_guided_beam` was
`#[ignore]`d and failing, named after exactly this. It is un-ignored and it
passes, and it now prints the measurement:

```
the plate carries the design momentum 1.4 as [1.3999999999999997, 1.3999999999999997,
1.3999999999999997, 1.3999999999999997, 1.3999999999999997] over five launch rays
```

1.3999999999999997 is 1.40 to two ulps — round-off, from `refract` normalising the
direction it returns and the trace normalising it again on the way in.

Two other `tests/coupler.rs` cases move with it: the face's two media are now
`(1.75, 1.70)` on the front and back instead of `(1.70, 1.75)`, and the file's own
header says plate-front / prism-back rather than the other way round.

### Every number that moved, old → new

The swap moves every traced number of the reflective family, because they were all
generated by this engine at the angle it actually delivered. Nothing else in the
tree moves: a cascade has no coupler.

| where | what | before | after |
|---|---|---|---|
| `tests/facet_array.rs` | the film grade along the array | 20 → 50 nm | **30 → 60 nm** |
| `tests/facet_array.rs` | `R` in the 63.43° out-coupling band | 1.85 → 10.84 % (s 1.95 → 11.35, p 1.76 → 10.34) | 4.10 → 15.11 % (s 4.31 → 15.77, p 3.90 → 14.44) |
| `tests/facet_array.rs` | `R` in the 10.30° ghost band | 0.36 → 1.82 % | 0.77 → 2.33 % |
| `the_facet_array_is_a_reflective_waveguide` | 40 facets, 25 rays at `1e-4`: delivered | 0.4970 | 0.5270 |
| " | edge | 0.2912 | 0.2102 |
| " | escaped | 0.1785 | 0.2068 |
| " | cutoff | 3.34e-2 | 5.59e-2 |
| " | interactions per ray | 836 | 884 |
| " | deliveries per ray | 11.8 | 12.0 |
| `the_out_coupled_pupil_is_roughly_uniform` | min/max | 0.358 | 0.466 |
| " | nine-point | 0.464 | 0.466 |
| " | the ungraded array's min/max | 0.088 | 0.112 |
| " | its nine-point | 0.323 | 0.321 |
| `the_tree_size_table` (release, as §17.2 prints it) | 40 facets, interactions per ray at `1e-4` / `1e-6` / `1e-8` / `1e-10` | 794 / 6 660 / 102 681 / 924 471 | 880 / 12 238 / 200 820 / 2 914 973 |
| " | 30 facets | 507 / 4 862 / 51 300 / 436 188 | 539 / 7 840 / 80 108 / 1 177 374 |
| " | 20 facets | 264 / 2 473 / 15 233 / 117 420 | 285 / 3 609 / 20 200 / 260 114 |
| " | 10 facets | 107 / 665 / 1 995 / 9 703 | 117 / 888 / 2 545 / 18 096 |
| " | the 2-D array, 26 facets | 2 109 / 28 079 / 339 799 / 5 647 679 | 2 118 / 29 605 / 359 499 / 6 191 992 |
| `tests/differentials.rs`, the polarized H2 case | the deterministic reference's pupil grid | 16 × 16 | **64 × 64** |
| " | the reference's differential energy | 0.146107 | 0.137028 |
| " | the roulette's, 24 batches × 64 rays | 0.146331 ± 0.000079 | 0.137300 ± 0.001287 |
| `tests/irradiance_tubes.rs`, the 40-facet case | sheets | ≥ 40 (the bound passed) | **30** |
| `taffeta-py/tests/test_facets.py` | the bench ledger: delivered | 0.496964 | 0.527050 |
| " | edge | 0.291155 | 0.210240 |
| " | escaped | 0.178462 | 0.206799 |
| " | cutoff | 3.342e-2 | 5.591e-2 |
| " | interactions per ray | 836.2 | 883.6 |
| " | uniformity min/max, nine-point | 0.358, 0.464 | 0.466, 0.466 |
| " | the ungraded array's | 0.088, 0.323 | 0.112, 0.321 |
| " | the two stacks' `R`, out band | 0.0185, 0.1084 | 0.0410, 0.1511 |
| " | the two stacks' `R`, ghost band | 0.0036, 0.0182 | 0.0077, 0.0233 |
| `taffeta-py/examples/facet_waveguide.py` | the printed uniformity line | `min 0.0354 max 0.0988, min/max 0.358` | `min 0.0450 max 0.0966, min/max 0.4658` |

### The grade, and why it had to move

The bench's film was graded **20 → 50 nm**, and that grade was tuned against the
wrong launch. At the design angle the same grade is not merely worse than it was —
it is worse than doing nothing, which is the one thing a graded array must not be:

| grade (nm) | min/max | nine-point | the ungraded array's min/max / nine-point |
|---|---|---|---|
| 20 → 50 (as it was) | 0.315 | 0.315 | 0.206 / **0.502** |
| 25 → 55 | 0.386 | 0.386 | 0.153 / 0.401 |
| 25 → 60 | 0.374 | 0.374 | 0.111 / 0.316 |
| **30 → 60** | **0.466** | **0.466** | 0.111 / 0.316 |
| 30 → 65 | 0.456 | 0.456 | 0.080 / 0.247 |
| 35 → 65 | 0.386 | 0.559 | 0.080 / 0.247 |

On the corrected launch the old grade delivers 0.4102 with a nine-point of 0.315
where a flat 50 nm film delivers a nine-point of **0.502**, so the fixture's own
"the grading is what does it" claim would have been false. 30 → 60 nm is a plateau
point rather than a lucky one: 30 → 65 nm lands within 0.01 of it, and every grade
around it is in the half-to-two-thirds band the test names. The reason the grade
had to move is the geometry the fix restores: at 53.13° the guided beam meets a
facet every `2 t tan θ = 4.00 mm` instead of 3.65 mm, so a bounce crosses more
facets at the design tilt (63.43°, the peak of the film's barrier band) than it did
at 50.56°, and the same ramp over-depletes.

### Three claims that had to be restated, not just renumbered

- **The scalar re-weight table** keys a branch weight on
  `(surface, region, branch_kind)` and stores the first weight it observes for that
  key, so it is exact only while every *delivered* path meets each key at one
  incidence angle (as `BeamResult::observed_weights` says). The corrected launch
  delivers facet back-reflection ghosts that cross the plate's faces at a second
  angle, starting at depth 12, so the scalar half of
  `tests/beam_reweight.rs::scalar_reweight_matches_full_retrace_to_1e_12_on_cascade_and_facets`
  now stops at `FACET_SCALAR_DEPTH = 11`, the depth at which the delivered map has
  stopped changing. The dense coverage is not lost: the polarized table keys its
  coating queries on `cos θ_i` as well and has no such limit, and
  `polarized_reweight_matches_full_retrace_to_1e_12_on_facet_array_and_cascade`
  covers this same fixture and design pair at depth 14, passing.
- **The polarized H2 differential reference** had to refine its pupil grid from
  16 × 16 to 64 × 64. It is a differential estimate and it was no longer converged
  once the deliveries land where the design puts them: 8 × 8 reads 0.146463,
  16 × 16 0.146107, 32 × 32 0.127285, 64 × 64 0.137028, 128 × 128 0.137057,
  against the roulette's 0.137300 ± 0.001287 on 24 batches × 64 rays. The sequence
  is not monotone because the estimate samples a beam fan, but 64² and 128² agree
  to 2e-4 relative and both agree with the draw to 0.2 %.
- **The Stokes parity of a bin** in `test_facets.py` is no longer uniform. For a
  linear-s state through isotropic films every delivered beam is fully s in its own
  `(ŝ, p̂)` basis, so `|S1| = S0` per beam; a bin that receives both parities
  reports `|S1| < S0` (0.16 % at worst here), because the engine reports Stokes in
  each hit's own pair. The old launch happened to land one parity per bin, which is
  why the equality used to hold to 1e-12. The test now asserts `|S1| ≤ S0`,
  `S2 = S3 = 0` exactly, and that the mixing is present — and says why.

### The cascade is bit-identical

`tests/beam.rs`'s 40-mirror cascade was fingerprinted in both trees — 47 surfaces
with their names, roles, media, frames as bits and coating names, then one ray's
whole `TraceResult` and a 4 × 4 `BeamTracer` field — and the two outputs are
**identical to the character** apart from the two timing fields (`visibility_ns`,
`interact_ns`): same `delivered 0.0015023012498913623`, same
`edge 0.9984976987501069`, same 42-step path, same detector polygon to the last
bit. It has to be: a cascade has no coupler, and the only other change on this
branch — a rim's `WallBehaviour` carrying a `CoatingSide` — hands an `Absorbing`
wall the same `Arc<Absorbing>` it always did.

## 7. The Python suite

`crates/taffeta-py/tests/test_coating_side.py` — the binding's names, the
`ValueError` for a degenerate `facing` direction, `side=`/`with_side` round trips on
all three specs, the three builders' coat methods, and the asymmetric
`Coating.sample` premise.

**Run here**, unlike the first pass: a venv (`python -m venv .venv-py`, numpy 2.5.5,
pytest 9), `maturin develop` from `crates/taffeta-py`, then
`.venv-py/Scripts/python.exe -m pytest tests/test_coating_side.py`:

```
8 passed in 0.04s
```

It passed **2 of 8** before, and the two failures were real, both in the step-1
binding rather than in the tests' expectations:

- `CoatingSide.front().flipped()` repr'd as `facing (-0.000, -0.000, -1.000)`. A
  negated zero is a sign flip, not a coordinate; `repr` now tidies zero components
  (`<CoatingSide facing (0.000, 0.000, -1.000)>`).
- `test_the_coating_samples_differently_from_its_two_sides` got the same `R` from
  both sides, to 3e-16 (`0.29915362883287` twice). The fixture was not absorbing:
  `Material.constant` took a real index only, so the stack was lossless — and a
  *lossless* stack between equal media really is two-sided-symmetric (`R + T = 1`
  with `T` invariant, so `R` is too; the side only shows once something absorbs,
  which is exactly what the Rust fixture's `k = 0.03` is for). The binding now takes
  **`Material.constant(name, index, extinction = 0.0)`**, the Python fixture uses
  `k = 0.03` as the Rust one does, and the premise holds: `R = 0.233157936890813`
  from the front against `0.310862342374130` from the back, a difference of
  `0.0777`, with `T = 0.633648431090172` both ways (to 6e-16).

Two other suites were run against the rebuilt extension, because this commit
touches what they exercise: `tests/test_facets.py` — the migrated
`IncouplingPrism` / `FacetArray.attach` path end to end — **11 passed**, and
`tests/test_reweight.py` together with `tests/test_coatings.py` (the latter for the
`Material.constant` signature) — **12 passed**. Nothing else in the Python tree was
run; `tests/` holds 20 files and the rest are untouched by this branch.

## 8. The rim's coating side

`WallBehaviour::Coated` is the last surface kind to get a `CoatingSide`, and it is
the one that needed it most: a wall's local `+z` is its **outward** normal
(`EdgeWalls::surface` builds it with `Frame::looking_along(origin, edge.outward())`),
so a rim's front — local `−z` — is the plate's *inside*, and a stack written from
inside is the raw stack. That reading has always been the type's meaning; it is now
stated instead of implied:

```rust
pub enum WallBehaviour {
    Absorbing,
    Polished,
    Coated { coating: Arc<dyn Coating>, side: CoatingSide },
    Mirror,
}
```

with four ways to say it: `WallBehaviour::coated(coating)` — the default,
`CoatingSide::Front`, "listed from the plate's side" — `coated_from(side, coating)`,
`.with_side(side)` on a value that already carries a stack, and `.side()` to read it
back. `EdgeWalls::coated_from(side, coating)` does the same for all four edges. The
interaction is the one door that needs the direction, so its signature says so:
`interaction(axis: Vec3)` orients the stack against the surface's local `+z` —
`plate.rs`'s walls, `prism.rs`'s side faces and ends, `solid.rs`'s faces and the
viewer's editor each pass their own frame's axis, and a stack listed from outside
the plate goes in behind `Reversed`.

Nothing moves by default, and the test proves it rather than asserting it: with
`CoatingSide::Front`, `CoatingSide::orient` hands back the coating itself, the same
`Arc`, so a rim built before the field existed is built the same way now.

`tests/coating_side.rs::a_rim_carries_its_stack_from_the_plate_side_by_default` is
the asymmetric-stack test: one slab, one beam running along `−x` into the `−x` wall
at normal incidence, a detector inside the plate on the reflected side, and the same
shape as the rest of that file — the traced `delivered`/`escaped` compared with the
coating evaluated **directly** at the flag the geometry says to pass. Between glass
and air that stack reads `R = 0.18242830502655918` from the plate's side and
`0.1717875203153403` from outside, so the two readings cannot hide in a rounding.
The test checks

- the default against the stack's front `R` and `T`, bit for bit identical to
  `CoatingSide::Front` spelled out;
- `CoatingSide::Back` against the back `R` and `T`;
- `CoatingSide::FacingDirection(−x)` identical to `Front` and
  `FacingDirection(+x)` identical to `Back` — a direction resolves against the
  wall's outward normal, so the plate's side is the one a beam travelling *into*
  the wall arrives from;
- `EdgeWalls::coated` carrying `Front` to every edge, and `with_side` leaving a
  wall that has no stack alone.

The Python binding grew `WallBehaviour.coated(coating, side=None)`, `.side` and
`.with_side(..)`; `_taffeta.pyi` and `CHANGELOG.md` say the same.

## 9. The gate, run on this tree

Every command below was run from the worktree root on the final state of this
revision. The tails are pasted as they printed (the target paths elided to `…` in
the test list only).

**`cargo fmt --all -- --check`** — exit 0, no output.

**`cargo clippy --workspace --all-targets -- -D warnings`**

```
    Checking taffeta-py v0.2.0 (C:\Users\Main\orca\workspaces\Taffeta\coating-side\crates\taffeta-py)
    Finished `dev` profile [unoptimized + debuginfo] target(s) in 24.11s
```

**`cargo test --workspace`**

```
     Running tests\beam.rs (…\beam-c33da63576fb609e.exe)
test result: ok. 9 passed; 0 failed; 2 ignored; 0 measured; 0 filtered out; finished in 45.86s

     Running tests\beam_reweight.rs (…\beam_reweight-9a9b15bf724023ea.exe)
test result: ok. 9 passed; 0 failed; 1 ignored; 0 measured; 0 filtered out; finished in 74.80s

     Running tests\coating_side.rs (…\coating_side-ec34ed8ce3d28bae.exe)
test result: ok. 13 passed; 0 failed; 0 ignored; 0 measured; 0 filtered out; finished in 0.02s

     Running tests\coupler.rs (…\coupler-ac231f7e540d88f7.exe)
test result: ok. 10 passed; 0 failed; 0 ignored; 0 measured; 0 filtered out; finished in 0.21s

     Running tests\differentials.rs (…\differentials-e316c01fbcba97b8.exe)
test result: ok. 7 passed; 0 failed; 1 ignored; 0 measured; 0 filtered out; finished in 1.42s

     Running tests\facet_array.rs (…\facet_array-fa5c78cc22222592.exe)
test result: ok. 19 passed; 0 failed; 11 ignored; 0 measured; 0 filtered out; finished in 83.36s

     Running tests\in_coupler.rs (…\in_coupler-e8f58896b6b73371.exe)
test result: ok. 4 passed; 0 failed; 0 ignored; 0 measured; 0 filtered out; finished in 0.00s

     Running tests\irradiance_tubes.rs (…\irradiance_tubes-aa30614baade52c2.exe)
test result: ok. 7 passed; 0 failed; 2 ignored; 0 measured; 0 filtered out; finished in 3.76s

…
   Doc-tests taffeta_waveguide

running 1 test
test crates\taffeta-waveguide\src\coupler.rs - coupler (line 25) ... ok

test result: ok. 1 passed; 0 failed; 0 ignored; 0 measured; 0 filtered out; finished in 0.01s

all doctests ran in 1.19s; merged doctests compilation took 1.11s
```

Over the whole run: **1 226 passed, 0 failed, 79 ignored**, across 101 test binaries
and the doctests. The ignored ones are the `--release --ignored` benches and the
release speed tables; the tree table of §17.2 and the reference of §17.3 were
re-measured on this tree by running them in release, and the wall-clock tables were
not.

**`RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps`**

```
    Finished `dev` profile [unoptimized + debuginfo] target(s) in 4.39s
   Generated C:\Users\Main\orca\workspaces\Taffeta\coating-side\target\doc\taffeta\index.html and 8 other files
```

**`cargo check -p taffeta-py`**

```
    Checking taffeta-py v0.2.0 (C:\Users\Main\orca\workspaces\Taffeta\coating-side\crates\taffeta-py)
    Finished `dev` profile [unoptimized + debuginfo] target(s) in 5.44s
```

**`cd viewer && cargo check --workspace`**

```
    Finished `dev` profile [unoptimized + debuginfo] target(s) in 33.01s
warning: the following packages contain code that will be rejected by a future version of Rust: proc-macro-error2 v0.2.1
note: to see what the problems were, use the option `--future-incompat-report`, or run `cargo report future-incompatibilities --id 1`
```

**The Python suite** — a venv (`python -m venv .venv-py`, numpy 2.5.5, pytest 9.2.0),
`maturin develop --release` from `crates/taffeta-py`, then
`.venv-py/Scripts/python.exe -m pytest tests`:

```
........................................................................ [ 52%]
.................................................................        [100%]
137 passed in 19.26s
```

That is the whole directory, not the four files the last revision ran, and it is
green against the corrected launch: `test_facets.py` (11), `test_examples.py`
(11, including the re-graded `facet_waveguide.py`), `test_overhead.py` and the rest.
The overhead tests compare against a Rust baseline and need the release extension —
`maturin develop` alone builds a debug one and trips their 5 % gate.

## 10. What is left

- **The bench's own timings.** §17.4–§17.9 of the milestone report quote wall-clock
  numbers measured at the pre-fix launch, on a machine that was shared that day.
  They are left as they were measured and flagged there as such; re-benching is a
  measurement session of its own, not a consequence of the two-line fix.
- `SlabBuilder`'s grating regions are not involved in any of this, and neither is
  a coupler's interface once it is a part: a `Regional` interaction's own coating
  still wins over a face's, unchanged. A grating in-coupler as a `Coupler` variant
  is room the enum leaves and nothing more.
- The `CoatingLut` comparison in §3 lives in `taffeta-waveguide`'s tests, which
  read the table's `max_error`/`max_power_error` as the bound. `taffeta-coatings`
  has its own LUT tests; neither borrows the other's tolerance.
- *Closed since: the eyebox turns every hit into the detector's axes, see the
  [Stokes rotation report](stokes-rotation-report.md).* The **parity of a bin's Stokes** (§6) is the engine reporting Stokes in each
  hit's own `(ŝ, p̂)` pair, so a bin that mixes parities cannot be read as a
  lab-frame Stokes vector. A global basis at a detector would be a change to
  `taffeta-core`'s recording, not to any fixture; nothing in this branch depends
  on it, and the one test that used to is restated honestly.

