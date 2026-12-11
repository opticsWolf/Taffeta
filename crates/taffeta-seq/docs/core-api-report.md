# Core API changes from the seq and waveguide milestones

Report of the six items proposed in `crates/taffeta-seq/MILESTONE.md` §6 and
`crates/taffeta-waveguide/docs/milestone-1-report.md` §6, implemented in
`taffeta-core`, `taffeta-seq` and `taffeta-waveguide`. Nothing outside those
three crates was touched (`polarization/` and core `coating.rs` untouched), and
nothing is committed. Units stay mm, nm and `f64`.

`cargo test --workspace`: **525 passed, 0 failed, 2 ignored**. `cargo clippy
--workspace --all-targets`: no code warning; the only message is the workspace
manifest's `unused workspace dependency taffeta-io`, which is the other worker's
crate and the root manifest (out of scope here). For the three crates alone:
**274 tests passing in 20 targets** (core 139, seq 77, waveguide 58).

| Crate | Before | After |
|---|---|---|
| `taffeta-core` (lib) | 131 | **139** |
| `taffeta-seq` (25 lib + 1 doc + integration) | 73 | **77** |
| `taffeta-waveguide` (lib + integration) | 56 | **58** |

Measured numbers are unchanged: Cooke EFL **50.001378 mm**, Double Gauss EFL
**100.207237 mm** / BFL **61.420024 mm**, waveguide out-coupled series
**0.3 / 0.21 / 0.147 / 0.1029**, GuidedGrating TIR **0.6** with order −1 at
**0.4**, and the evanescent case's TIR at **1.0**.

## 1. Interaction kind

**Added** (`taffeta_core::interaction`, re-exported from the crate root):

```rust
pub enum InteractionKind {
    Refract, Reflect, Diffract, ThinLens, PassThrough, Absorb, Composite,
}

pub trait Interaction {
    fn kind(&self) -> InteractionKind { InteractionKind::Composite }
    fn is_reflective(&self) -> bool { matches!(self.kind(), InteractionKind::Reflect) }
}

pub struct Coated { pub interaction: Arc<dyn Interaction>, pub coating: Arc<dyn Coating> }
```

* `kind()` is implemented by every core interaction: `Refractive → Refract`,
  `Reflective → Reflect`, `Diffractive → Diffract`, `ThinLens → ThinLens`,
  `PassThrough → PassThrough`, `Absorbing → Absorb`, `Coated` forwards its
  inner kind, and `taffeta_waveguide::grating::Regional → Composite` (its
  behaviour depends on the hit).
* `kind()` has a default of `Composite` so that the change stays additive: an
  interaction implemented outside these crates compiles untouched, and its
  answer ("depends on the hit") is honest rather than wrong.
* `is_reflective()` is now derived from `kind()`; `Reflective`'s hand-written
  override is gone (the derivation gives the same answer), `Diffractive` keeps
  its own because a grating's side is a parameter, `Regional` forwards its
  default region, and `Coated` forwards.

**Removed from `taffeta-seq`:** `SurfaceAction` entirely — the enum, its
`is_reflective`/`is_diffractive`, `SeqSurface::action`, `ResolvedSurface::action`
— plus the constructors that existed only to set it (`SeqSurface::refracting`,
`SeqSurface::mirror`) and the `validate` check that an action contradicted its
interaction. `SeqSurface::new` is now
`SeqSurface::new(surface: Surface, medium_after: Arc<dyn Material>, thickness_mm: f64)`.
What a surface does is its interaction; `ResolvedSurface::kind()` and
`ResolvedSurface::is_reflective()` expose it for reports. `frames()` folds on
`interaction.is_reflective()`.

The block reason is derived from what came back: when an interaction appends no
branch, `trace` reads `interaction.kind()` — `Diffract` means `Evanescent` (no
order propagates), anything else means `Absorbed`. `BlockReason` itself is
unchanged.

**New tests.** core `every_interaction_says_what_it_does` (all seven kinds, and
the `Composite` default through a local wrapper), core
`reflectivity_follows_the_kind_unless_it_depends_on_a_parameter`; seq
`a_mirror_row_folds_and_is_reflective` now asserts the interaction's `kind()`.
The seq integration tests were updated mechanically (the action argument is
gone); the reported numbers do not move.

## 2. Per-interaction coating

**Added:** `fn coating(&self) -> Option<&dyn Coating> { None }` on
`Interaction`, and in `Surface::interact`:

```rust
coating: self.interaction.coating().or(self.coating.as_deref()),
```

`Coated` (above) is the wrapper that gives any interaction its own coating; it
also installs that coating in the `Context` it hands down, so it is
self-contained when called without a `Surface`.

**Design choice: the region resolves the coating.** `Interaction` has no hit
point, so `Regional` (the only interaction whose coating can depend on where
the ray lands) resolves the footprint first and hands its sub-interaction a
`Context` whose coating is the region's, falling back to the face's:

```rust
let inner = self.resolve(p.x, p.y);
let coating = inner.coating().or(ctx.coating);
inner.interact(&Context { coating, ..*ctx }, out);
```

That keeps the trait hit-free (no `coating_at(&Hit)` on the trait, no change to
`Surface::interact`'s signature), applies exactly the same
interaction-wins-surface-falls-back rule as the surface, and satisfies
`Regional::interact`'s contract: `Surface` never sees the region, so this is the
only place the resolution can happen. `Regional::coating()` returns `None` — the
face's coating is already in the context.

**New tests.** core `an_interactions_own_coating_wins_over_the_surfaces` (a 5 %
interaction coating beats the face's 20 %, and an uncoated interaction falls back
to the 20 %). waveguide `a_region_carries_its_own_coating`: one plane face,
`Regional` whose default is an AR-coated branching refractor and whose footprint
holds a bare guided grating — the hit at x = 5 gives the 1 %/99 % split, the hit
at x = 0 gives the grating's 0.6/0.4 branches with no Fresnel split, and the
same face with an uncoated default keeps all the power, which is the control.

## 3. Guided order 0 in core `Diffractive`

**Added:** `pub guided_order0: bool` on `Diffractive` (`Diffractive::ideal` sets
it false). The `orders` vector keeps its `Vec<i32>` type; the task offered
per-order `Side` *or* an equivalent such as this, and the flag is the equivalent
with the smaller surface — `orders` stays a list of integers, so no existing
construction site changed shape.

**Behaviour with the flag set:** the primary branch is order 0, a plain
refraction or total internal reflection at the face
(`snell::refract_or_reflect`, kind `Refracted` or
`TotalInternalReflection`), carrying `1 − Σ` of the efficiencies of the listed
orders that actually propagate, clamped to [0, 1] and omitted when nothing is
left. Every listed order (except 0) follows with its own efficiency and side.
`"order 0 reflects by TIR and order −1 transmits out"` is now one core value:

```rust
Diffractive { side: Side::Transmit, design_order: 0, orders: vec![-1],
              guided_order0: true, efficiency: Some(Arc::new(TableEfficiency { .. })) }
```

**Energy split.** Unchanged and now documented on the type: with an efficiency
model each order carries exactly the efficiency the model gives it and nothing
is renormalized, so a table that sums to less than one leaves the difference as
lost power; the *only* renormalized weight is the guided term, which by
definition takes what the leaving orders do not. Both are covered by tests.

**No more silent block.** An evanescent design order no longer returns early:
it is dropped, every other listed order that propagates is still emitted, and
the evanescent ones are dropped one by one. The ray is only reported
`Evanescent` when *nothing* came back.

**A transmitted order past the critical angle reflects.** An order whose
momentum fits the incident medium but not the exit medium is emitted as
`BranchKind::TotalInternalReflection` instead of vanishing — the physics below
the grating cutoff, and what makes order 0 guided even without the flag.

**`GuidedGrating` shrank to a preset.** `taffeta_waveguide::grating::GuidedGrating`
is now a newtype over the core `Diffractive` with `new(phase, orders,
efficiency)`, `with_table(phase, orders) -> Self` and `diffractive() -> &Diffractive`;
its own `interact`, `order_direction` and efficiency bookkeeping are deleted
about 100 lines. Its two existing tests are unchanged, byte for byte, and still
report 0.6 TIR + 0.4 order −1, and 1.0 TIR when order −1 is evanescent.

**New tests.** core `order_0_reflects_by_tir_and_the_other_order_leaves` (the
whole waveguide out-coupler in core, including the mirrored direction and the
0.6/0.4 split), core
`an_evanescent_design_order_still_emits_the_other_propagating_ones` (design order
3 dropped, orders 0 and 1 emitted at exactly 0.3 and 0.6, total 0.9 — the lost
0.1 is not shared out), core
`a_transmitted_order_past_the_critical_angle_reflects_by_tir`, and seq
`an_evanescent_design_order_follows_an_order_that_does_propagate` (no block, the
trace follows order 1, throughput 0.5, sin θ = 0.5).

## 4. Non-finite index guard

**Added** in `taffeta-core/src/surface.rs`:

```rust
fn check_indices(n1: Index, n2: Index) -> Result<()>;   // Error::InvalidParameter
```

called as the first statement of both `Surface::trace` and `Surface::interact`,
so a non-finite real or imaginary part is rejected before any geometry, Fresnel
or Snell evaluation. A real part of `NaN` from a material outside its model range
can no longer become NaN directions and hit points.

Both callers surface it as an error, never as geometry:

* `taffeta-seq`: `trace` propagates it as `SeqError::Core(InvalidParameter)`
  (its documented "only a genuinely broken core call" channel); `ParaxialSystem`
  already refuses a non-finite index with `SeqError::Analysis`.
* `taffeta-waveguide`: the tracer's `Surface::interact` call propagates it as
  `Error::Core(InvalidParameter)`.

**New tests.** core `a_non_finite_index_is_an_error_before_any_geometry` (NaN
`n1` and infinite `n2`, on a geometry the ray would miss, then on a real hit;
nothing is produced), seq `an_undefined_index_is_an_error_not_nan_geometry`, and
waveguide `an_undefined_index_is_an_error_not_nan_geometry` — each with a
material that answers NaN.

## 5. Surface role

**Where it went, and why: `taffeta_seq::system`, not core `Surface`.**

* Only the sequential engine consumes it: `bfl()`, the analyses and the presets.
  Nothing in core or in the waveguide needs a stop or an image plane.
* A role is a position in an *ordered stack* — the stop, the image plane, a
  dummy row. A `Surface` on its own has no stack to be at, and core `Surface`
  stays its pure composition of geometry, interaction, coating, aperture and
  frame. Adding a required public field there would also reach every
  constructor outside these crates for no consumer.
* `taffeta-waveguide` already has a `SurfaceRole` of its own, and it means a
  different axis (energy ledger: `Optical` / `Detector`). Keeping the
  prescription role in the crate that reads stacks avoids a third meaning for
  the same word in core.

**Added:**

```rust
pub enum SurfaceRole { Normal, Stop, Image, Dummy }   // Default = Normal
impl SurfaceRole { fn is_optical(&self) -> bool; fn is_image(&self) -> bool; fn name(&self) -> &'static str }
```

`SeqSurface` gained `pub role: SurfaceRole` and `with_role`; `ResolvedSurface`
carries `role` on through resolution (and reports `kind()`/`is_reflective()`
besides).

**The stop moved to the role.** `SequentialSystem::stop_index` (the field) is
gone; the declaration is the row whose role is `Stop`:

* `SequentialSystem::with_stop(index) -> Result<Self>` sets the role and returns
  `SeqError::IndexOutOfRange` when the index is not a surface.
* `SystemBuilder::with_stop(index)` keeps its builder-time index and applies the
  role in `build`, returning the same `IndexOutOfRange` (the existing test's
  `{ index: 4, count: 1 }` is unchanged).
* `SequentialSystem::stop_index()`, `ResolvedSystem::stop_index()` and
  `effective_stop()` read the role; `effective_stop()` still falls back to the
  first row with an aperture, so undeclared designs behave as before.
* `validate()` now rejects two `Stop` rows or two `Image` rows (a role is one
  position), replacing the old action-versus-interaction check.

**The image is a role.** `ResolvedSystem::image_index()` is the `Image` row, else
the last row; `image()` uses it; `last_optical_index()` is the last `Normal` or
`Stop` row. `SequentialSystem::with_image_plane` marks the plane it appends
`Image`.

Uses:

* `ParaxialSystem::bfl()` measures from `last_optical_index()` (private
  `bfl_index`, falling back to the last row), so appending an image plane no
  longer changes the back focal distance. `focus_distance_from(i)` is unchanged.
* `SpotDiagram`, `RayFan` and `OpdFan` read `TraceResult::record_at_image(system)`
  (new: the `Image` row, else the last row) instead of the last record;
  `TraceResult::image_record()` is kept as "the last record reached".
* Presets are unchanged prescriptions: the Cooke triplet and the Double Gauss
  still declare their stop through the builder, and the plano-convex's image
  plane is now a row with the `Image` role.

**New tests.** seq `roles_declare_the_stop_and_the_image_surface` (builder index
lands on row 6's role; no image row means the last row; resolution keeps the
role; `kind()` reads through), seq
`an_image_role_does_not_move_the_back_focal_distance` (Double Gauss BFL
identical to the last bit with and without a 5 mm image plane, 61.418 ± 0.01,
and `last_optical_index` skips it), and `validation_rejects_a_malformed_prescription`
extended with a two-stop stack.

## 6. `Frame::folded` convention (docs only)

`taffeta_core::Frame::folded` gained a "Convention: total internal reflection
does not fold" section: a fold is declared, not discovered; a ray that total
internally reflects inside a `Refractive` face keeps its frames unfolded, so a
sequential prescription declares the face where the TIR must redirect the rest
of the system `Reflective` (as sequential prisms and periscopes are written).
No code change.

## Files

* `crates/taffeta-core/src/interaction.rs` — `InteractionKind`, `kind()`,
  `coating()`, `is_reflective()` default, `Coated`, `Diffractive::guided_order0`,
  guided and TIR-fallback branches, new tests.
* `crates/taffeta-core/src/surface.rs` — `check_indices` in `trace`/`interact`,
  per-interaction coating, new tests.
* `crates/taffeta-core/src/frame.rs` — `folded` convention docs.
* `crates/taffeta-core/src/lib.rs` — re-export `Coated`, `InteractionKind`.
* `crates/taffeta-seq/src/{system,trace,paraxial,builder,presets,lib}.rs`,
  `src/analysis/{spot,opd}.rs` — `SurfaceAction` removed, `SurfaceRole` added,
  role-driven stop/image/`bfl`, index error propagation.
* `crates/taffeta-seq/tests/{model,diffractive,aiming,mirrors,opd,paraxial_vs_real,prism}.rs`
  — mechanical updates for the two API changes, plus the new tests above.
* `crates/taffeta-waveguide/src/{grating,trace,lib}.rs` — `Regional` kind and
  per-region coating, `GuidedGrating` as a preset over the core type, index
  error test, docs.
