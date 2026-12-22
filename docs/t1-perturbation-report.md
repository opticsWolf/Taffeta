# T1 perturbation foundation report (0.2.0 Wave 2)

- Date: 2026-12-22
- Base commit: `db09c64`
- Scope: `docs/implementation-plan-0.2.0.md` A6 T1 and
  `docs/plan-2026-12.md` §"Monte Carlo manufacturing tolerances from ISO 10110"
  through T1.

## 1. What landed

T1 provides the engine hooks and perturbation vocabulary. No `taffeta`
tolerance-model code (T2), Sobol/Monte-Carlo runner (T3), or compensator pass
(T4) is included.

### `taffeta-core`

- **`ShiftedMaterial`** (`crates/taffeta-core/src/material/shifted.rs`,
  re-exported from `taffeta_core::material` and `taffeta_core`):

  ```rust
  pub struct ShiftedMaterial {
      pub base: Arc<dyn Material>,
      pub delta_nd: f64,
      pub dispersion_scale: f64,
  }
  ```

  It evaluates

  ```text
  n'(λ) = n(λ) + Δn_d + (n(λ) − n_d)·k
  ```

  with the imaginary part of the base index untouched, and delegates
  `name`, `validity_nm`, `nk_env` and `nk_on`. The d-line index is exact:
  `n'(d) = n_d + Δn_d`. `ShiftedMaterial::new` takes an explicit `(Δn_d, k)`;
  `ShiftedMaterial::from_abbe_shift(base, delta_n, delta_vd_pct)` computes
  `k = (n_d + Δn_d − 1)/((n_d − 1)(1 + Δv_d/100)) − 1`, so `V'_d` equals
  `V_d·(1 + Δv_d %)` at the shifted `n_d`, preserving partial dispersion.
  A zero shift is the identity bit for bit, including on vacuum/constant
  materials; a nonzero Abbe shift of a material with no finite dispersion is
  rejected rather than silently ignored.
  Zero and explicit index-only shifts also work for materials whose wavelength
  band excludes the d line. A regression test covers scalar and batched index
  queries, including preservation of signed zero.

- **`SagDelta`** (`crates/taffeta-core/src/geometry/sag_delta.rs`, re-exported
  from `taffeta_core::geometry` and `taffeta_core`) and
  **`Zernike::delta`**:

  ```rust
  pub struct SagDelta {
      pub base: Arc<dyn Geometry>,
      pub zernike: Zernike,
  }
  ```

  `z(x, y) = z_base(x, y) + Zernike departure`. Only the Zernike polynomial
  terms of `zernike` are added; its own base-conic fields are ignored (use the
  existing `Zernike` directly for a conic base). `SagDelta::from_coefficients`
  and `Zernike::delta` build a pure departure with zero base conic. With all
  coefficients zero, `SagDelta` delegates `sag`, `sag_gradient`, `shape_operator`,
  both intersection doors and `radial_profile` to `base` bit for bit, so a
  zero form perturbation stays on the base geometry's radial packet fast path.
  A non-zero departure returns `radial_profile() == None`, so it falls off the
  packet fast path as the design expects. Rotationally symmetric deltas
  (only `m = 0` terms non-zero) report `is_rotationally_symmetric()` from the
  base and their terms.

### `taffeta-seq`

- **Local break/return pairs** (`SeqSurface::local_break` and
  `SeqSurface::with_local_break` in `crates/taffeta-seq/src/system.rs`).
  `break_before` still composes into the carried axis and moves all later
  surfaces. `local_break` moves only that surface's frame: `place()` keeps the
  nominal frame as the carried axis, so the return half is exact by
  construction. It adds no thickness, no aperture and no traced row, and a
  zero break is the identity bit for bit.

  The design describes the return as a zero-thickness, no-aperture surface. It
  is implemented analytically on the target row instead of as a traced dummy
  surface. That keeps surface indices, stop roles and downstream trace records
  stable under perturbation, avoids an extra intersection/record per perturbed
  surface, and makes the return exact rather than a floating-point inverse of a
  `CoordinateBreak`. The local pair also does not move the fold axis of a
  perturbed mirror; neighbours stay nominal.

- **`SurfacePerturbation`** (`crates/taffeta-seq/src/perturbation.rs`,
  re-exported from `taffeta_seq`):

  ```rust
  pub struct SurfacePerturbation {
      pub surface: usize,
      pub geometry: Option<Arc<dyn Geometry>>,
      pub medium_after: Option<Arc<dyn Material>>,
      pub thickness_mm: Option<f64>,
      pub local_break: Option<CoordinateBreak>,
  }
  ```

  Builder methods (`with_geometry`, `with_medium_after`,
  `with_thickness_mm`, `with_local_break`) and `is_noop` are provided.

- **`SequentialSystem::perturbed(&[SurfacePerturbation]) -> SequentialSystem`**
  and **`try_perturbed(...) -> Result<SequentialSystem>`**. `perturbed` clones
  the built system rather than rebuilding from rows, so resolved glasses,
  catalogue names, stop/image roles and solved geometry stay intact. Entries
  apply in slice order; `None` fields keep the current value and a later `Some`
  replaces the same field. A zero-valued entry is skipped, and an empty slice
  returns a clone bit for bit equal to the nominal system. `perturbed` ignores
  an out-of-range surface index; `try_perturbed` reports it as
  `SeqError::IndexOutOfRange` and rejects a non-finite thickness or an invalid
  local break before applying. The infallible variant leaves those malformed
  values for `resolve()`/`validate()` to report.

No packet code, core interaction path, `docs/results.md`, implementation-plan
file or `okfgraph.toml` was changed. Other Wave 2 edits visible in the shared
checkout (the `taffeta-waveguide` coherence work) were left untouched.

## 2. Format 1 tolerance mapping

`taffeta-io`'s Format 1 structs are the source of these fields:
`docs/format-1.md`, `taffeta-io/src/document/tolerances.rs` and
`taffeta-io/src/document/common.rs` / `assembly.rs`. T1 supplies the hook for
each mapped code; the sampling rules, findings and datum/placement-graph logic
belong to T2 in `taffeta`.

### 2.1 Mapped by the T1 vocabulary

| Format 1 field (ISO code) | Design mapping (T2 to implement) | T1 hook |
|---|---|---|
| `SurfaceTolerances.radius_mm` (Ø radius) | `1/(R + ΔR)`; flat skipped; if form power A is also stated, only radius is sampled and a finding names the dropped power (`double_counts_radius`) | `SurfacePerturbation.geometry` (new `Conic`/`Asphere`/freeform) |
| `SurfaceTolerances.form.power_fringes` / `power_nm` (`3/A`) | `ΔPV = A·λ/2`, `Δc = 8·ΔPV/D²`, applied as a curvature change to stay rotationally symmetric; test wavelength `form.test_wavelength_nm` else document else 546.07 nm; `D` is the clear aperture until a test-diameter field exists | `SurfacePerturbation.geometry` (curvature-shifted rotationally symmetric geometry) |
| `SurfaceTolerances.form.irregularity_fringes` / `irregularity_nm` (`3/(B)`) | default astigmatism Noll 5/6 at random orientation scaled to PV `B·λ/2` over `D`; opt-in half-astigmatism/half-spherical and low-order Noll 5–11 models | `SurfacePerturbation.geometry` with `SagDelta` (or existing `Zernike` on a conic) |
| `SurfaceTolerances.form.rot_sym_fringes` / `rot_sym_nm` (`3/(B/C)`) | primary spherical Noll 11 scaled to PV `C·λ/2` | same `SagDelta` hook |
| `SurfaceTolerances.form.rms_t_nm`, `rms_i_nm`, `rms_a_nm` | same shapes scaled to RMS; `rms_a` excludes rotational terms, `rms_i` excludes power, `rms_t` includes power; fringes win with a finding if both are stated | same `SagDelta`/geometry hook (T2 computes coefficients) |
| `SurfaceTolerances.centering.tilt_arcmin`, `decenter_mm`, `datum_ref` (`4/`) | 2-D vector capped at σ; sphere: tilt only, lateral decenter adds nothing (finding if both); asphere: independent tilt/decenter; datum decides which surfaces move; each perturbed surface gets a local break/return | `SurfacePerturbation.local_break` (or `SeqSurface::local_break`) |
| `SurfaceTolerances.to_next_mm` | axial gap sampled in `[nominal + minus, nominal + plus]`, asymmetric bands shifted about their centre; placement graph decides what moves downstream | `SurfacePerturbation.thickness_mm` |
| `ComponentTolerances.center_thickness_mm` | component centre thickness; cemented-stack total is a check | `SurfacePerturbation.thickness_mm` (per affected row) |
| `BulkTolerances.delta_n`, `delta_vd_pct` (ISO 12123) | `ShiftedMaterial` on the glass; d-line exact, `V_d·(1 + Δv_d %)`, partial dispersion preserved; `PerElement` default, `PerGlass` by sharing the shifted material for one glass name | `SurfacePerturbation.medium_after` wrapping the surface's current medium; `ShiftedMaterial::from_abbe_shift` |

Notes for T2:

- `medium_after` is the medium on the far side of a surface; for a lens/cemented
  element the glass is carried by the entry surface's `medium_after`, matching
  the builder. Object-space material is not addressed by `perturbed`; if a
  design tolerances the object medium, set `SequentialSystem.object` (public)
  to the shifted material after cloning.
- `SurfacePerturbation` does not inspect geometry for curvature; T2 must
  construct the replacement geometry (for conic/asphere radial shapes
  `radial_profile()` and `base_conic()` / `radial_coefficients()` expose the
  base; `SagDelta` wraps any base for a form departure).
- `local_break` is relative to the nominal frame, including any nominal
  `break_before`; the return restores the nominal carried axis exactly.

### 2.2 Explicit mapping omissions and gaps

These existing Format 1 fields have **no T1 perturbation mapping**. Each is
listed so nothing is silently dropped; T2 should emit them as findings or leave
them for a later design.

| Format 1 field | Status / reason |
|---|---|
| `SurfaceTolerances.slope` (`peak`, `rms`, `unit`, `sampling_length_mm`, `sampling_interval_mm`, `evaluation`, `area`) | **Omission.** Added to Format 1 after the tolerancing design; the design gives no slope-to-perturbation rule and T1 has no slope perturbation type. Could later become a Zernike/sag shape, but that mapping is not defined. |
| `ComponentTolerances.wavefront` and `AssemblyTolerances.wavefront` (`13/`: power/irregularity/rot-sym/RMS, pass, test geometry, `target_zernike_nm`) | **Omission.** The design does not say how a component/assembly wavefront requirement decomposes into surface perturbations. Not mapped to rays by T1 (and would need a decision on single/double pass and target subtraction). |
| `SurfaceTolerances.coating_spec` (`coating_spec` requirements, area, imperfections, ISO 10110-9) | **Omission.** Format 1 explicitly says no code evaluates a stack against these requirements in version 1; T1 adds no coating tolerance perturbation. |
| `TestArea` on `form`, `imperfections`, `slope`, `wavefront`, `coating_spec` (`shape` / `subaperture_diameter_mm`, `all_subapertures`, `decenter_mm`) | **Omission.** T1 has no sub-aperture deformation region; the design scales form over the clear aperture and notes a future test-diameter field. The existing `area` field is not consumed by T1. |
| `SurfaceTolerances.imperfections` (`5/`: count, grade, coating blemish, long scratches, edge chips, area) | **Not mapped, report only** by design. |
| `SurfaceTolerances.texture` (`-8`: grade, roughness, waviness, PSD, rms slope, lay, deprecated `rq_nm`) | **Not mapped, report only** by design. |
| `SurfaceTolerances.lidt` (`6/`) | **Not mapped, report only** by design. |
| `BulkTolerances.imperfections` / `MaterialImperfections` (`0/` stress birefringence, `1/` bubbles, `2/` inhomogeneity, striae and striae wavefront class/directions, `no_requirement`) at finished part scope | **Not mapped, report only** by design; stress birefringence needs the polarized path. |
| `BulkTolerances.blank` (`00/ 01/ 02/`, raw blank) | **Not mapped, report only** by design. |
| `ComponentTolerances.assembly_material` (`10/ 11/ 12/`, finished cemented assembly) | **Not mapped, report only** by design. |
| `BulkTolerances.lot_variation_n`, `lot_variation_vd_pct` | **Omission.** Delivery-lot spread, not the per-part `delta_n`/`delta_vd_pct`; the design's melt-correlation option covers only shared `PerGlass` draws of the mapped pair. |
| `ComponentTolerances.diameter_mm` | **Not mapped, report only** by design (changes clear aperture slightly). |
| `ComponentTolerances.general_mechanical`, `ComponentTolerances.untoleranced`, `TolerancingStandard` fields | **No perturbation.** Standards/general classes are metadata; the design explicitly says absent `untoleranced` means no Part 11 defaults, so no automatic tolerance expansion is done. |
| `Interfaces[i].tolerances.cement_wedge_arcmin` (`4/t`) and `bond_thickness_mm` (`-6`, interface scope) | **Omission.** Existing Format 1 assembly fields; assembly/mount tolerances are outside T1–T5 per the design's decisions. |
| `InstanceTolerances.centering`, `InstanceTolerances.axial_mm` | **Omission.** Assembly/mount placement tolerances are not ISO 10110 proper and are expressly outside T1–T5 in the design decisions. |
| `Conventions.test_wavelength_nm` / `reference_wavelength_nm` | Not tolerances themselves; `test_wavelength_nm` is an input to T2 fringe-to-nm conversion (default 546.07 nm), not a perturbation. |
| `fabrication`, `meta`, names/notes, coating references | Not tolerance blocks; no perturbation. |

## 3. Validation, as run

All commands were run on the shared checkout with T1 edits only; the checkout
had concurrent `taffeta-waveguide` work from another track, so the full
workspace gate was not run.

| Check | Command | Result |
|---|---|---|
| Shifted material unit tests | `cargo test -p taffeta-core --lib material::shifted` | `5 passed; 0 failed` |
| SagDelta unit tests | `cargo test -p taffeta-core --lib geometry::sag_delta` | `4 passed; 0 failed` |
| Core library suite | `cargo test -p taffeta-core --lib` | `256 passed; 0 failed; 4 ignored` |
| Perturbation module unit test | `cargo test -p taffeta-seq --lib perturbation` | `1 passed; 0 failed` |
| T1 integration tests | `cargo test -p taffeta-seq --test t1_perturbation` | `7 passed; 0 failed` |
| Seq library suite | `cargo test -p taffeta-seq --lib` | `82 passed; 0 failed` |
| Existing break/mirror and paraxial tests | `cargo test -p taffeta-seq --test mirrors --test paraxial_vs_real` | `7 passed` and `4 passed` |
| Formatting | `rustfmt --edition 2024 --check` on the touched files | clean |
| Clippy | `cargo clippy -p taffeta-core -p taffeta-seq --all-targets -- -D warnings` | clean |
| Docs | `RUSTDOCFLAGS="-D warnings" cargo doc -p taffeta-core -p taffeta-seq --no-deps` | clean |

### 3.1 Bit-exact zero perturbation

`crates/taffeta-seq/tests/t1_perturbation.rs::zero_perturbation_is_bit_identical_to_nominal`
builds the Cooke triplet with an image plane and checks that `perturbed(&[])`
and a slice of no-op `SurfacePerturbation` entries:

- keep the same `Arc` allocation for every geometry and `medium_after`;
- reproduce every frame's origin and rotation matrix bit for bit;
- reproduce the probe ray's whole `TraceResult` bit for bit (records including
  local points, normals, directions, segment and OPL fields, exit ray, totals);
- reproduce paraxial EFL and BFL exactly.

`zero_sag_delta_is_bit_identical_and_keeps_the_packet_fast_path` checks that a
zero `SagDelta` geometry swap has identical frames and trace bits and
`PacketProgram::compile` still returns `Some`; a non-zero Noll 5/11 departure
changes the ray and returns `None` from `compile`. `ShiftedMaterial` zero shifts
are bit-identical at the tested wavelengths, and the integration test also
checks a zero material perturbation on the singlet is trace-bit-identical.

### 3.2 Local break/return and sphere centering

`local_break_moves_only_its_own_surface` checks:

- a local break moves the targeted surface and leaves the next surface and the
  image plane's frame bits unchanged;
- a local break on the middle surface leaves the surface before and after it
  bit-identical to nominal;
- a zero local break is the nominal system bit for bit, including the trace.

`a_break_followed_by_its_return_with_no_surface_between_is_bit_identical`
builds two adjacent reference-plane rows with a `break_before` and its
`reversed()` return:

- the following surface's frame is bit-identical to the plain stack for a pure
  decenter, and downstream hit/exit/OPL/throughput bits are identical (the
  moved break row's own local record necessarily changes);
- for a general tilt+decenter the returned frame agrees to `< 1e-14` in origin
  and rotation and the final hit/direction agree to `< 1e-13`, with no
  vignetting change and no blocked trace;
- a local break/return pair on a dummy row leaves the next surface frames
  bit-identical and does not clip the ray.

The design sentence "a sphere tilted by σ traces identically to a sphere
decentered by R·sin σ" has an O(σ²) axial caveat. The exact equivalent of a
sphere tilted about its vertex is a vertex offset
`R·(axis_tilted − ẑ)`, whose transverse part is `R·sin σ` and whose axial part
is `R·(cos σ − 1)`. The test verifies the exact offset traces within `1e-11`
mm. At `R = 50 mm`, `σ = 0.01°`, the lateral-only `R·sin σ` decenter leaves a
`1.565e-8 mm` image residual against the omitted axial term `7.615e-7 mm`; it is
consistent with the design's stated centre-of-curvature approximation and is
reported here rather than hidden.

### 3.3 Finite-difference sanity check

`a_single_perturbation_matches_a_finite_difference_sensitivity` uses an
N-BK7 plano-convex singlet with the 95 mm image plane and the image height of a
fixed off-axis probe ray as the scalar observable. It compares `perturbed`
against systems built directly through `SystemBuilder` at `t ± h` and `R ± h`
(`h = 1e-5` mm), with no perturbation code in the direct path:

| Perturbation | Perturbed central slope | Direct central slope |
|---|---|---|
| centre thickness `t` | `1.298427620977e-3` | `1.298427620977e-3` |
| front radius `R` | `3.409398846577e-2` | `3.409398846577e-2` |

The perturbed systems match the directly built systems' trace results bit for
bit at both `+h` and `-h`; the forward difference from nominal is also checked
against the central derivative at the `O(h)` scale. This is a plumbing and
derivative sanity check, not a substitute for the T2/T4 per-tolerance
sensitivity pass.

## 4. Residual gaps and notes

- T2's `ToleranceModel`, sampling distributions, findings/datum/placement-graph
  mapping, and the `taffeta` tolerance bridge are not implemented here. The
  table in §2 is the proposed mapping; §2.2 lists the unmapped Format 1 fields.
- `SagDelta` has no conservative miss-cull slab (a non-zero departure solves
  from the base-conic seed and Newton without a box test). Correctness tests
  pass; per-trial cost with/without form tolerances remains a T2/T3/T4
  measurement.
- `SagDelta` adds only the Zernike departure; it does not expose a generic
  curvature-change operation. T2 must rebuild a radial base geometry for a
  radius/power perturbation. Freeform radius changes were not given a helper.
- `perturbed` has no object-space material entry; object medium can be replaced
  through the public `SequentialSystem.object` field if needed.
- Deterministic local tests were run on the shared checkout; the full workspace
  gate and release benches were not (other tracks were active). No commits,
  pushes or publishing were done.

## 5. Proposed `docs/results.md` amendment

Replace the open-items row:

> | Monte Carlo manufacturing tolerances (T1–T5) | after Phase K (design) | designed only; the ISO 10110 fields it needs are in place (`d5b2e4c`–`c30a9b2`) | **not started** | T1 perturbation model, then the Sobol sampler already in core |

with:

> | Monte Carlo manufacturing tolerances (T1–T5) | after Phase K (design) | **T1 landed**: `ShiftedMaterial` (index and Abbe shift exact at d, dispersion scaled), `SagDelta` + `Zernike::delta` (base-plus-Zernike with zero-delta bit identity and radial fast-path retention), `SeqSurface::local_break` / `with_local_break` (exact local break/return), and `SurfacePerturbation` + `SequentialSystem::perturbed` / `try_perturbed`; zero perturbation is bit-identical, and perturbed thickness/radius slopes match directly built finite differences (`1.298427620977e-3` and `3.409398846577e-2`). The Format 1 field mapping and explicit omissions are in the report. | **T1 met; T2–T5 not started** | T1 perturbation model, then T2's Format 1 `ToleranceModel` and the Sobol sampler already in core; [T1 report](t1-perturbation-report.md) |

The `T1 met` statement is limited to the T1 engine hooks; T2–T5 remain open,
and §2.2 of the T1 report lists the existing Format 1 fields with no T1 mapping
(slope, component/assembly wavefront, coating requirements, test areas,
assembly/interface/instance tolerances, lot variation, and the report-only
imperfection/texture/LIDT/diameter fields).
