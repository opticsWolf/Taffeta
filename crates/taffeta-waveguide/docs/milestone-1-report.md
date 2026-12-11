# taffeta-waveguide — first milestone report

Branch `master`, uncommitted. All edits are inside `crates/taffeta-waveguide/`
(9 source files, 5 test files, one shared test fixture). Nothing in
`taffeta-core`, `taffeta-seq`, `taffeta-coatings`, the root `Cargo.toml`,
`Cargo.lock`, `collect/` or `NOTICE.md` was touched.

Verification on this machine:

```
cargo test -p taffeta-waveguide        → 56 passed, 0 failed (33 lib + 23 integration)
cargo clippy -p taffeta-waveguide --all-targets → 0 warnings from this crate
cargo build --workspace                → ok
```

## 1. Modules

| Module | Lines | One line |
|---|---|---|
| `error` | 37 | `Error` (`InvalidParameter`, `ShapeMismatch`, transparent `Core`) + `Result`, plus the `positive`/`non_negative` validators the builders use. |
| `rng` | 108 | xoshiro256\*\* seeded through SplitMix64, plus `Rng::stream_seed` so ray *i* of a batch gets its own decorrelated stream; no `rand`. |
| `path` | 77 | `PathStep` (surface, branch kind, energy, point) and `PathRecord` with `surface_ids`, `kinds`, `tir_count`, `orders`, `final_energy`. |
| `scene` | 264 | `Scene` of `SceneSurface { surface, front, back, role, name }`, nearest-hit over all surfaces in any order, `SurfaceRole::{Optical, Detector}`, and the `BroadPhase` trait with `LinearScan` as the BVH seam. |
| `trace` | 514 | The branching tracer: work stack of weighted `Ray`s, `TraceMode::{Deterministic, RussianRoulette}`, `TraceConfig`, `TraceResult` with the closed four-bucket ledger, `DetectorHit`, rayon batch in input order. |
| `grating` | 519 | `Regional` (pick a sub-`Interaction` by local hit point), `GuidedGrating` (order 0 guided, listed orders diffracted out), `GradedProfile` + `UniformProfile`/`LinearRamp`/`Table1D`, `GradedEfficiency`. |
| `plate` | 478 | `SlabBuilder`/`Plate` (thickness, index material, in-coupler/fold/out-coupler `GratingSpec` footprints per `Face`), `CascadeBuilder`/`Cascade`/`MirrorSpec` (N tilted embedded partial mirrors, one `Coating` each), `equal_output_reflectances`. |
| `source` | 448 | `FieldGrid` × `PupilGrid` × wavelength list → `Vec<SourceRay>` with radiometric flux weights, `SourceGrid::flux_per_field`/`weight`. |
| `eyebox` | 457 | `Eyebox` detector-plane accumulator (bins by field × λ × eyebox (x, y)) and `Uniformity` (`min`, `max`, `min_over_max`, nine-point ratio, `occupied`/`bins`). |

### Public API summary

```rust
// scene
Scene::new() / push / with / with_broad_phase / surfaces / surface / len
Scene::nearest(&Ray, t_min, &mut Vec<usize>) -> Result<Option<(usize, SurfaceHit)>>
SceneSurface::new(surface, front, back) / detector / named / media(front_face, λ)
pub trait BroadPhase { fn candidates(&self, count, &Ray, &mut Vec<usize>) }

// trace
Tracer::new(&Scene, &TraceConfig).trace(&[Ray]) -> Result<Vec<TraceResult>>
Tracer::trace_one(&Ray, seed) -> Result<TraceResult>
TraceConfig { mode, energy_cutoff, max_depth, t_min, seed, max_paths, max_interactions }
TraceResult { input, delivered, absorbed, cutoff, escaped, detector_hits, paths,
               tir_count, interactions, max_depth } + accounted/imbalance/closes
TraceMode::{Deterministic, RussianRoulette}

// grating
Regional::new(default).region(Aperture, Arc<dyn Interaction>) / resolve(x, y)
GuidedGrating::{new(phase, orders, eff), with_table(phase, [(order, η)])}
GradedEfficiency::{replacing(profile, order), scaling(profile, order, base)}
Table1D::new(x_mm, η) / LinearRamp::new((x0, η0), (x1, η1)) / UniformProfile(η)

// plate
SlabBuilder::new(plate, ambient, d)?.size(hw, hh)?.region(Face, GratingSpec).build()?
GratingSpec::{new(footprint, Λ, azimuth, orders, eff), with_table(...), interaction()}
CascadeBuilder::new(plate, ambient, d)?.size(..)?.mirror(MirrorSpec)?.build()?
MirrorSpec::new(center, hw, hh, tilt_deg, coating)

// source, eyebox
SourceGrid::{new, with_axes, with_fields, with_pupil, with_total_flux, rays}
FieldGrid::{axial, new, symmetric_x} / PupilGrid::{point, square, disc}
Eyebox::{new, from_source, accumulate, accumulate_batch, map, delivered, launched,
         efficiency, efficiency_all, uniformity, wavelength_uniformity, closes}
```

## 2. Tests and the numbers they measure

`cargo test -p taffeta-waveguide` — 56 tests, all passing.

### Integration: `tests/light_pipe.rs` (3)

| Test | Measured |
|---|---|
| `tir_bounces_without_loss_and_exits_where_the_geometry_predicts` | 15 TIRs, matching a hand-rolled zig-zag; exit point `(20.5, 0, 0.125)` mm against the predicted value to `< 1e-9`; `delivered = 1.0` to `< 1e-15`, `absorbed = cutoff = 0`; ledger closes to `< 1e-12`. |
| `a_pipe_without_an_end_wall_lets_everything_escape` | 15 TIRs, `escaped = 0.75` to `< 1e-15`. |
| `a_ray_below_the_critical_angle_leaks_out` | 0 TIRs, `escaped = 1.0`. |

### Integration: `tests/in_coupler.rs` (4)

| Test | Measured |
|---|---|
| `the_in_coupled_beam_carries_the_grating_momentum` | `n·s_x = 1.3999999999…` vs `λ/Λ = 532/380 = 1.4` (error `< 1e-12`); `s_x = 0.7778 = λ/(nΛ)`; momentum `> 1`, so guided. |
| `the_in_coupled_beam_is_guided_by_tir` | `tir_count ≥ 2`, `absorbed = 0`, `escaped = 1.0`, ledger `< 1e-12`. |
| `below_cutoff_the_order_is_evanescent_and_absent` | Λ = 200 nm at 532 nm in n = 1.8: no `Diffracted` branch at all; the single remaining branch is the order-0 refraction carrying the **whole** 1.0 (the absent order claims no power). |
| `an_evanescent_coupler_leaves_no_guided_light` | 0 TIRs, `escaped = 1.0`. |

### Integration: `tests/pupil_expansion.rs` (7)

| Test | Measured |
|---|---|
| `out_coupled_energies_follow_the_geometric_series` | η = 0.3, N = 4 from geometry: out-coupled `0.3, 0.21, 0.147, 0.1029` (error `< 1e-12`); `delivered = 0.7599 = 1 − 0.7⁴`; `escaped = 0.2401`; `absorbed ≈ 5.6e-17`; ledger `< 1e-12`. |
| `a_graded_out_coupler_flattens_the_series` | η_k = 1/(N−k) as a `Table1D` at the measured hit positions: four beams of `0.25` each (error `< 1e-12`), `delivered = 1.0`, `escaped = 0`, eyebox nine-bin `min/max = 1 − 2e-16`. |
| `a_linear_ramp_beats_a_constant_out_coupler` | ramp 0.2 → 0.8 over the coupler: `min/max ≈ 0.48` against the constant coupler's `0.7³ = 0.343`. |
| `russian_roulette_agrees_with_the_deterministic_series` | 20 000 seeds, η = 0.3: mean delivered `0.7597` vs deterministic `0.7599`, `3·SE = 0.0091`, inside it; every individual roulette trace closes its own ledger to `< 1e-12`. |
| `the_same_seed_gives_bitwise_identical_rayon_results` | 200 rays, `to_bits()` equality on delivered/escaped/cutoff and every detector hit; a different seed changes the draws. |
| `throughput_of_the_expansion_fixture` | see §5. |
| `the_expansion_fixture_is_what_it_says` | guards the fixture's own geometry (tan θ, N = 4, launch ray). |

### Integration: `tests/partial_mirror.rs` (4)

| Test | Measured |
|---|---|
| `ideal_mirrors_designed_for_equal_output_deliver_one_over_n_each` | 4 mirrors, `R_k = 1/(4−k)`: four beams of exactly `0.25`, `delivered = 1.0`, `absorbed = escaped = 0`. |
| `a_flat_cascade_decays_geometrically` | R = 0.3 each: `delivered = 0.7599`, `escaped = 0.7⁴ = 0.2401`. |
| `navette_partial_mirrors_close_the_ledger_with_absorption` | `NavetteCoating` + `LayerStack::partial_mirror` for targets 0.25/0.333/0.5/1.0 in TiO₂/SiO₂: four beams `0.2450, 0.2187, 0.1585, 0.1794`; `delivered = 0.8017`, `absorbed = 0`, `escaped = 0.1983`, imbalance `−6.7e-16`. These oxide stacks are lossless at their design point, so the deficit is the design error, not absorption. |
| `a_lossy_mirror_cascade_puts_the_deficit_in_absorbed` | same cascade with a k = 0.03 low film: each mirror's `R + T < 1`, `absorbed > 0`, and `delivered + absorbed + escaped = 1` to `< 1e-12`. |

### Integration: `tests/eyebox.rs` (5)

| Test | Measured |
|---|---|
| `efficiency_reproduces_the_analytic_out_coupler_series` | 9-pupil × η = 0.3: `Φ_eye/Φ_in = 0.75990` against `1 − 0.7⁴` (error `< 1e-12`); four occupied bins with `min/max = 0.7³ = 0.343`; binned flux equals the trace records to `< 1e-12`; `outside = 0`. |
| `a_symmetric_system_gives_a_symmetric_map` | mirrored in-coupler (±1 orders, 0.5 each) and two mirrored out-couplers on 15 × 3 bins: worst bin mismatch `0` (`< 1e-12`); efficiency `0.7599` as the single-sided series. |
| `uniformity_metrics_behave_as_documented` | flat map `min/max = nine-point = 1`; comb map `min/max = 1` but nine-point `< 0.5`; empty map `occupied = 0`. |
| `wavelength_uniformity_reports_the_colour_spread` | one λ → spread 1.0; out-of-range indices are errors. |
| `the_symmetric_in_coupler_emits_both_orders` | the ±1 orders are mirrored (`s_x` sum `< 1e-15`) and carry 0.5 each. |

### Unit tests (33) inside `src/`

`rng` (3: reproducibility, uniform statistics over 2·10⁵ draws, stream separation),
`scene` (3: nearest regardless of order, media follow the arrival side, misses escape),
`path` (2: empty record, surface ids / TIR count / orders / final energy), `grating` (6: region resolution, order −1 + TIR with `n·s = 1.4`,
evanescent order dropped, table interpolation/clamping, graded efficiency reads the hit point),
`plate` (4: media derived from the faces, regions land on their face, the inverse series,
mirrors embedded in the plate), `source` (5: single ray per λ, flux adds to the total,
single-axis field deflection, pupil stays in the launch plane, degenerate axes rejected),
`eyebox` (4), `trace` (7: mirror keeps energy, detector counts as delivered, depth limit closes,
Fresnel split closes, paths record interactions, roulette reproducible + closes,
roulette mean within 3 SE).

## 3. Clippy

```
$ cargo clippy -p taffeta-waveguide --all-targets
    Checking taffeta-waveguide v0.1.0 (D:\User\Documents\Rust\Taffeta\crates\taffeta-waveguide)
    Finished `dev` profile [unoptimized + debuginfo] target(s) in 0.79s
```

Zero warnings, zero errors from this crate (including tests). The only warnings
in the run come from a concurrent worker's `taffeta-coatings/src/lut.rs`
(3: two `needless_range_loop`, one `type_complexity`) — not mine, not touched.
No `unwrap`/`expect` outside `#[cfg(test)]`; `missing_docs` is clean.

## 4. Provenance and adaptations

| Adapted into | From | What was taken |
|---|---|---|
| `src/rng.rs` | tpt-optics @ 2169dbe, `crates/tpt-optics-core/src/rng.rs` (MIT OR Apache-2.0) | xoshiro256\*\* and SplitMix64 seeding verbatim in structure; added `stream_seed` for per-ray streams and dropped `libm`/Box–Muller (no scattering in this milestone). |
| `src/trace.rs` | tpt-optics @ 2169dbe, `crates/tpt-optics-geometric/src/nseq.rs` (MIT OR Apache-2.0) | The roulette scheme: pick a branch with probability proportional to its share, carry the full non-absorbed energy down it, deposit the absorbing share deterministically. |
| `src/trace.rs` | OpticsLab @ c17e08a, `crates/optics-nonseq/src/trace.rs` (MIT OR Apache-2.0) | The idea of the per-trace loss ledger, extended to the four buckets (`delivered`/`absorbed`/`cutoff`/`escaped`). |
| `src/scene.rs` | OpticsLab @ c17e08a, `crates/optics-nonseq/src/scene.rs` (MIT OR Apache-2.0) | Surface list + nearest-hit loop, rewritten on `taffeta_core::Surface` with per-side media and a `BroadPhase` seam. |

`rng.rs` is the one file whose upstream path is outside `collect/waveguide/src/`
(the collection does not include `tpt-optics-core`); it is the same upstream
commit, read from the vendored `tpt-optics/` tree.

Cited, no code: *Optimizing the uniformity and efficiency of AR waveguide
displays with an open-source beam tracing method*, Opt. Express,
doi 10.1364/OE.570463 — the repeated-grating beam model and the graded
out-coupler idea, in `grating.rs`, `plate.rs` and `eyebox.rs` module docs.

## 5. Throughput

Release, `cargo test --release -p taffeta-waveguide --test pupil_expansion
throughput -- --nocapture`, 32 logical cores, rayon over input rays:

```
throughput: 50000 rays, 670000 interactions in 26.081 ms = 1917119 rays/s, 2.57e7 rays·hits/s
throughput: 50000 rays, 670000 interactions in 27.751 ms = 1801750 rays/s, 2.41e7 rays·hits/s
throughput: 50000 rays, 670000 interactions in 28.412 ms = 1759820 rays/s, 2.36e7 rays·hits/s
```

So roughly **1.8 M rays/s and 2.4–2.6 × 10⁷ rays·hits/s** for the 1-D expansion
fixture (13.4 interactions per ray: in-couple, 8 TIRs, 4 out-couples). The
fixture has 3 surfaces, so the linear scan costs 3 `Surface::intersect` calls
per hit — the number will fall with a real plate and is what a `BroadPhase`
implementation exists to fix.

## 6. Core change proposals

Nothing in `taffeta-core` had to change for this milestone, and no local
workaround is a hack. Three proposals, in order of how much they would buy:

1. **Per-`Interaction` coating.** `taffeta_core::surface::Surface::interact`
   passes `self.coating` into `Context`, so every region inside a `Regional`
   wrapper shares the face's one coating. A real plate wants an AR coating on
   the plain face and a different (or no) coating on the out-coupler region.
   Proposal: `pub trait Interaction { ... fn coating(&self) -> Option<&dyn Coating> { None } }`
   and in `Surface::interact`, `coating: self.interaction.coating().or(self.coating.as_deref())`.
   Today the workaround is to give each mirror its own `Surface` (fine for the
   cascade, awkward for regions on one face).

2. **Guided gratings in `Diffractive`.** `Diffractive` emits one `Side` for all
   orders and, when the design order is evanescent, `interact` returns early and
   the ray stops; its order 0 at a guided angle is evanescent, so it cannot
   express "order 0 total-internally reflects, order −1 leaves". That is the
   whole waveguide loop. Proposal: either a `guided_order0: bool` on
   `Diffractive`, or let each entry of `orders` carry its own `Side`. I
   implemented `taffeta_waveguide::grating::GuidedGrating` instead, which means a
   sequential trace cannot get the same physics without this crate.

3. **Minor:** `Diffractive::interact` silently blocks a ray whose design order is
   evanescent; emitting the other non-evanescent orders (or documenting the
   blocking) would make the behaviour predictable.

## 7. Open problems and what is deliberately not here

- **Linear scan only.** `Scene::nearest` tests every surface; a 3-surface plate
  is fine, a 40-mirror cascade is 40 intersections per hit. `BroadPhase` is the
  seam; no AABB tree was written (out of scope).
- **`Regional` has no per-region coating** (see proposal 1), and it reports the
  *default* interaction's paraxial power, which is arbitrary when regions differ.
  Paraxial tracing is not part of this engine.
- **Graded out-coupler is 1-D** (`Table1D`, `LinearRamp`, `UniformProfile`).
  A 2-D profile is one more `GradedProfile` impl; nothing else changes.
- **No anti-aliasing of the eyebox**: a hit lands in one bin. The nine-point
  ratio is the metric that tolerates that; a binned map with few hits per bin is
  under-resolved, and a sub-bin spread would be the next refinement.
- **The plate has no side walls.** Light that reaches the plate edge leaves the
  scene rather than refracting out of a side face; the fixtures rely on that
  (`escaped` is the guided leftover). A real plate wants side surfaces.
- **Roulette and the eyebox**: the roulette mode delivers one branch per ray, so
  a roulette eyebox map needs many more rays than the deterministic one. No
  importance sampling, no path reuse across an optimisation loop yet (the
  paper's "trace each beam once and reuse" is the next milestone).
- **`TraceConfig::max_interactions`** is a safety cap, not a model: reaching it
  puts the remaining branches in `cutoff`.
- **Not touched, per the brief**: BVH, triangle meshes, scatter lobes,
  polarization, file formats.

## 8. Notes for the coordinator

- `taffeta-coatings` was transiently unbuildable while a concurrent worker was
  mid-edit (`src/lut.rs:282`, `with_critical_nodes` arity), which blocks this
  crate's integration tests because it is a dev-dependency. It was fixed by that
  worker and the final run above is green against the fixed version; the
  excursion is worth knowing about because it silently breaks every crate that
  dev-depends on it.
- `taffeta-waveguide/Cargo.toml` was left alone. `rayon`, `thiserror` and
  `taffeta-core` were already dependencies, and the `[dev-dependencies]` on
  `taffeta-coatings`/`taffeta-materials` was already in the working tree when I
  started (it shows as modified against `HEAD`, which is the scaffold's change,
  not mine). No new dependency was added.
- The only file I added outside `src/` and `tests/` is this report at
  `crates/taffeta-waveguide/docs/milestone-1-report.md`.
