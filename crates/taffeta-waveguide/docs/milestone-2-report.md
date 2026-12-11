# taffeta-waveguide — side walls, 2-D grading, sub-bin eyebox, broad phase

Second milestone for the waveguide engine. All edits are inside
`crates/taffeta-waveguide/` (`src`, `tests`, `docs`); nothing in
`taffeta-core`, `taffeta-seq`, `taffeta-coatings`, `taffeta-materials`,
`taffeta-io`, the root `Cargo.toml` or `Cargo.lock` was touched. No dependency
was added.

Verification on this machine:

```
cargo test -p taffeta-waveguide            → 108 passed, 0 failed (52 lib + 56 integration),
                                             5 ignored (the cost measurements)
cargo clippy -p taffeta-waveguide --all-targets → 0 warnings from this crate
cargo test --workspace                     → 696 passed, 0 failed
```

Milestone 1's numbers still hold unchanged: the out-coupled series
`0.3 / 0.21 / 0.147 / 0.1029`, `delivered = 0.7599`, the graded flat map and the
roulette agreement all come out bit for bit as before, and the throughput of
the expansion fixture is unchanged (§4).

§7 is the broad phase this milestone left as an open problem in §6: a real
bounding-volume hierarchy behind `BroadPhase`, the bounds it is built from, the
tests that pin it to the linear scan, and what it costs and buys.

## 1. API added

```rust
// scene — the ledger learns a fifth bucket
SurfaceRole::{Optical, Detector, Edge}
SceneSurface::{with_role, detector, edge}          // edge() is with_role(Edge)
TraceResult { ..., edge }                          // delivered+absorbed+edge+cutoff+escaped = input
TraceResult::accounted()                           // includes edge

// plate — the four edge faces of a slab
pub enum Edge { MinusX, PlusX, MinusY, PlusY }      // index(), outward(), label(), ALL
pub enum WallBehaviour { Absorbing, Polished, Coated(Arc<dyn Coating>) }
pub struct EdgeWalls                               // Default = absorbing()
EdgeWalls::{absorbing, polished, coated, open, edge, behaviour, is_open}
SlabBuilder::walls(EdgeWalls) -> Self              // default: absorbing rim
Plate::walls: Vec<usize>                           // ids, indexed by Edge::index
Plate::wall(Edge) -> Option<usize>

// grating — 2-D graded profiles
pub struct Table2D { x_mm, y_mm, efficiency }      // bilinear, clamped outside
Table2D::{new, uniform, at_node}; impl GradedProfile
pub struct SeparableProfile { x, y }               // xy product
SeparableProfile::new(Arc<dyn GradedProfile>, Arc<dyn GradedProfile>)

// eyebox — sub-bin deposition
pub enum SubBin { Nearest, CloudInCell }           // Default = Nearest
Eyebox::with_sub_bin(SubBin) / with_sub_bin_spreading(); Eyebox { sub_bin }

// bvh — a real broad phase (§7)
pub struct Aabb { min, max }                       // world mm, axis-aligned
Aabb::{from_points, union, is_empty, center, extent, contains, ray_entry}
pub enum BoundKind { Flat, Sampled, Unbounded }
pub struct SurfaceBound { aabb: Option<Aabb>, kind: BoundKind }
pub fn surface_bounds(&SceneSurface) -> SurfaceBound
pub struct Bvh                                     // impl BroadPhase
Bvh::{new, with_min_surfaces, always_tested, node_count, is_built}
pub const DEFAULT_MIN_SURFACES: usize              // 8
Scene::{build_bvh, with_bvh, use_linear_scan, set_broad_phase, broad_phase}
BroadPhase::{name, candidates, nearest}            // `nearest` is new, with a default
```

`lib.rs` re-exports `Edge`, `EdgeWalls`, `WallBehaviour`, `Table2D`,
`SeparableProfile` and `SubBin` alongside the existing names, and now also
`Aabb`, `BoundKind`, `Bvh`, `DEFAULT_MIN_SURFACES`, `SurfaceBound` and
`surface_bounds`.

## 2. What each change does

### Side walls (`plate.rs`, `scene.rs`, `trace.rs`)

A slab now has six surfaces: the two large faces, then four edge walls in
`Edge::ALL` order. A wall is a plane on the outline whose local `+z` is the
outward normal (`Frame::looking_along`), so the plate material is on its front
side and the ambient behind it, with an aperture that spans exactly the
thickness and the side it closes — a ray outside the plate's outline crosses
the wall's plane without hitting it. The walls are perpendicular to both large
faces, so they cannot collide with a guided ray bouncing between the faces;
they only catch the light that reaches the rim.

Each edge takes its own behaviour:

| `WallBehaviour` | Interaction | `SurfaceRole` | Where the energy goes |
|---|---|---|---|
| `Absorbing` (default) | `Absorbing` (no branch) | `Edge` | `TraceResult::edge`, on its own |
| `Polished` | `Refractive::default()` | `Optical` | refracts out → `escaped`; TIR → stays guided |
| `Coated(c)` | `Coated(Refractive { branching: true }, c)` | `Optical` | `c`'s split; the reflected share stays guided |

The `edge` bucket is what makes an absorbing rim honest: without it the rim's
loss would be indistinguishable from a coating's absorption. `accounted()`
includes it, so the ledger identity is now
`delivered + absorbed + edge + cutoff + escaped = input`.

**Default on, with an opt-out.** `SlabBuilder` builds the absorbing rim unless
told otherwise, because a plate whose guided leftover silently leaves through
the rim reports an efficiency no physical part has. `EdgeWalls::open()` is the
pre-wall behaviour and is used by the fixtures that deliberately study an open
tube: `tests/light_pipe.rs::pipe()`, `tests/in_coupler.rs::plate_with()` and
`tests/support/mod.rs::expansion_plate()`. Their assertions — and therefore
every number in `docs/milestone-1-report.md` — are untouched; only the builder
call and one comment per fixture are new.
`expansion_plate_with_rim(…, EdgeWalls::absorbing())` gives the same fixture
with a rim, which is what the closed-plate tests use.

### 2-D graded profiles (`grating.rs`)

`Table2D` is a regular grid: `x_mm` and `y_mm` strictly ascending,
`efficiency[iy * x_mm.len() + ix]` row-major, bilinear between four samples and
**clamped** outside the grid (the same rule as `Table1D`, so a footprint a hair
larger than the tabulated area cannot switch the coupler off).
`Table2D::uniform(x0, x1, y0, y1, nx, ny, value)` builds a flat one.

`SeparableProfile` is the cheap factorised alternative: `at(x, y)` is
`x.at(x, y) * y.at(y, x)`, each factor queried so that its *first* argument is
the coordinate it varies along — that is what makes a 1-D `LinearRamp`/`Table1D`
usable on either axis. Documented on the type, because it is the one place
where argument order matters.

Neither needs an engine change: `GradedEfficiency` already reads
`ctx.hit.point` in the face's frame, so a 2-D profile is just another
`GradedProfile`. `profile.clone()` is available because `Table2D` is `Clone`
and `SeparableProfile` holds `Arc`s.

### Eyebox sub-bin spreading (`eyebox.rs`)

`SubBin::Nearest` — the default — is the existing behaviour: a hit lands in the
one cell that contains it. `SubBin::CloudInCell` assigns it bilinearly to the
up-to-four cells whose corners surround it (cell-centred coordinates, so a hit
at a cell centre is one cell and a hit on a cell corner is `4 × 0.25`). A
neighbour that falls off the grid — only possible in the half-cell border — is
folded back onto the edge cell, so weight is conserved exactly, never merely
approximately. `delivered`, `launched`, `outside` and the efficiency are
untouched: only the distribution inside the map changes.

The assignment is the standard cloud-in-cell deposition of particle-mesh codes
(Birdsall & Fuss, *Plasma Physics via Computer Simulation*, §8-3), cited in the
module documentation.

## 3. Tests added (43 new, 108 total)

### `tests/side_walls.rs` (9)

| Test | Measured |
|---|---|
| `a_ray_that_reaches_the_outline_hits_the_edge_wall` | a probe 0.5 mm inside the rim meets the `+x` wall, not the void; plate material on its inner side, ambient behind. |
| `a_ray_aimed_at_the_edge_is_absorbed_and_the_books_close` | guided ray (n = 1.5, `sin θ = 0.7`, so `n·sin = 1.05` at the faces): `edge = 0.75` exactly, `delivered = absorbed = escaped = cutoff = 0`, ledger `< 1e-12`, ≥ 10 TIRs before the rim. |
| `a_polished_edge_reflects_the_guided_ray_by_tir` | the rim returns one `TotalInternalReflection` branch with the whole 1.0 and `direction.x < 0`; a full trace with a depth limit keeps `edge = escaped = 0` and closes. |
| `a_coated_edge_splits_the_beam_between_the_guide_and_the_outside` | `IdealCoating::splitter(0.5)`: two branches of 0.5 each, the transmitted one leaving the part; in the trace `escaped = 0.5`, `cutoff = 0.5`, `edge = 0`. |
| `each_edge_keeps_its_own_behaviour` | three polished edges and an absorbing `+x`: the ray still stops at `+x` (`edge = 1.0`). |
| `delivered_plus_edge_plus_outside_equals_launched` | the expansion fixture with its default rim: `delivered = 0.7599` unchanged, `edge = 0.7⁴ = 0.2401`, `escaped = 0`, and `delivered + outside + lost = launched` through the eyebox. |
| `the_default_rim_is_absorbing_and_closes_every_bucket` | a default slab has four walls and the guided ray's whole energy lands in `edge`. |
| `an_open_slab_lets_the_guided_ray_leave` | `EdgeWalls::open()`: two surfaces, `escaped = 0.75`, `edge = 0`. |
| `the_rim_costs_one_interaction_and_changes_no_delivered_energy` | same fixture and rays, open against rimmed: 3 surfaces/670 000 interactions against 7 surfaces/720 000 (exactly one extra hit per ray), delivered equal to `< 1e-15`; prints the rays/s pair of §4. |

### `tests/broad_phase.rs` (13, of which 3 are ignored cost measurements — §7)

| Test | Measured |
|---|---|
| `the_hierarchy_answers_exactly_what_the_linear_scan_answers` | 5 fixtures × 2000 random rays each × 4 values of `t_min` (−5, 0, `1e-9`, 2 mm): identical surface index, identical `t` bit for bit, identical hit — 40 000 comparisons, on planes, on a curved glass pair and on a cascade. |
| `the_ledger_of_a_trace_is_bitwise_the_same_either_way` | the same five fixtures traced under both searches: `input`, `delivered`, `absorbed`, `edge`, `cutoff`, `escaped`, every detector hit, interactions, TIRs and depth equal to the bit. |
| `a_box_covers_the_sag_of_every_geometry_kind` | 11 geometries (plane, three conics, odd asphere, biconic, toroid, XY polynomial, Zernike, both Forbes) × 6 apertures × a tilted frame: all 133 078 densely sampled surface points lie inside the box, and a plane's box is `Flat`. |
| `a_surface_with_no_bound_goes_on_the_always_test_list` | no aperture, and a sphere whose aperture runs past its own edge, both report `Unbounded` and land in `Bvh::always_tested`; the scene still finds the bounded surface. |
| `the_thin_box_of_a_plane_keeps_a_ray_running_along_it` | the grazing ray, the parallel-but-off ray and the crossing ray agree between the two searches. |
| `a_tie_goes_to_the_lower_surface_id_whichever_search_finds_it` | three coincident planes → id 0 either way; a nearer plane in front of a tie wins from both. |
| `the_hierarchy_narrows_the_candidates_of_a_cascade` | 43 surfaces: the scan offers 43 candidates per ray, the hierarchy 4.4 on average. |
| `a_surface_pushed_after_the_build_falls_back_to_the_scan` | `build_bvh` then `push`: `broad_phase().name()` goes `bvh` → `linear scan`, and the new surface is found. |
| `a_small_scene_keeps_the_linear_scan_and_a_big_one_builds_the_tree` | a six-surface slab stays on the scan under the default crossover; forcing it builds a tree; a cascade past the crossover is indexed; `build_bvh`/`use_linear_scan` leave the surfaces alone. |
| `a_box_test_is_exact_at_its_own_faces` | the slab test: the entry parameter, `t_min` past the box, a ray running along a face is inside and one a hair outside is not, a ray parallel to a face but off it misses. |
| `throughput_of_the_fixtures_linear_against_the_hierarchy` | ignored: the §7 table. |
| `crossover_between_the_scan_and_the_hierarchy` | ignored: the §7 crossover table. |
| `cost_of_the_seam_against_the_old_inline_loop` | ignored: the scan through `Box<dyn BroadPhase>` against the old inline loop on a bare query loop. |

### `tests/graded_2d.rs` (6)

| Test | Measured |
|---|---|
| `a_2d_graded_out_coupler_changes_the_eyebox_map_in_the_expected_direction` | flat coupler `min/max = 0.343`; the same 2-D ramp rising 0.2 → 0.8 along x gives `0.48` (flatter); run the other way (0.8 → 0.2) it collapses below `0.343/2`, so the map follows the profile. |
| `an_inverse_series_2d_table_flattens_the_map_completely` | `Table2D` of `η_k = 1/(N−k)` at the four out-coupling positions: four beams of exactly 0.25, `min/max = 1`, delivered 1.0. |
| `a_2d_graded_coupler_follows_the_profile_at_the_hit_positions` | the delivered series equals the hand-rolled `e_k = r_k·η(x_k)`, `r_{k+1} = r_k(1 − η(x_k))` through the profile object itself, `< 1e-12`. |
| `a_2d_table_that_only_varies_along_x_matches_the_1d_ramp` | `Table2D` constant along y and the equivalent `LinearRamp` give identical beams (`< 1e-15`). |
| `a_separable_profile_reproduces_the_table1d_it_factorises` | `SeparableProfile(Table1D, UniformProfile(1))` reproduces the 1-D inverse series: four beams of 0.25. |
| `a_2d_table_is_exact_at_its_nodes_and_bilinear_between_them` | nodes exact, the rectangle centre is the mean of the corners, clamping outside, and `GradedEfficiency` reads the table at the hit point. |

### `tests/sub_bin.rs` (3)

| Test | Measured |
|---|---|
| `spreading_conserves_the_whole_weight_of_a_sparse_source` | 25 unit rays on the cell corners of a 4 × 4 map: both modes hold 25.0 to `< 1e-12`, same delivered flux, `outside = 0`. |
| `spreading_flattens_a_sparse_uniform_source` | the same uniform source: `min/max` improves from 0.25 to 0.44, every cell occupied. |
| `spreading_does_not_move_the_delivered_energy_of_a_real_waveguide` | 9-pupil expansion fixture: efficiency, `outside` and binned total identical (`< 1e-15`). |

### Unit tests (15 new inside `src/`, plus `bvh`'s own box tests via the integration file)

`plate` (3 new: walls look outward with the plate inside, an open slab has no
walls, a wall takes its edge's behaviour — plus the existing media test extended
to six surfaces),
`grating` (7 new: 2-D exact at nodes, bilinear between, clamped outside,
malformed grids rejected, uniform grid, separable product, 2-D table through
`GradedEfficiency`),
`eyebox` (5 new: spreading off by default, a bin centre stays in one cell, a bin
corner splits four ways, weight conserved and more cells touched, the border
half-cell fold),
`scene`/`trace` unchanged.

## 4. Throughput

Release, 32 logical cores, rayon over input rays, `cargo test --release -p
taffeta-waveguide …-- --nocapture`.

The milestone-1 benchmark (`tests/pupil_expansion.rs::throughput_of_the_
expansion_fixture`, 50 000 rays × 13.4 interactions, 3 surfaces, open rim):

```
before (HEAD, no walls):  1 747 677   1 680 983   1 678 140 rays/s
after  (all changes in):  1 795 803   1 773 597   1 729 434 rays/s
```

Same range; the fixture has no rim (`EdgeWalls::open()`), so nothing in this
milestone is on its hot path. What the rim costs, measured A/B on that same
fixture and the same rays (`tests/side_walls.rs`):

```
open: 3 surfaces, 50000 rays, 670000 interactions in 28.326 ms = 1 765 157 rays/s, 2.37e7 rays·hits/s
rim:  7 surfaces, 50000 rays, 720000 interactions in 32.116 ms = 1 556 866 rays/s, 2.24e7 rays·hits/s
```

So four more surfaces in the linear scan cost about 12 % on this fixture and
one extra interaction per ray. That is the `BroadPhase` seam's problem, not the
rim's: the scan is linear, so 7 surfaces is 3.5× the intersection work of 2.
(Re-measured while §7 was written: the 12 % does not reproduce — see §7.5. The
extra interaction does.)

## 5. Decisions worth knowing

- **The rim is on by default.** A default slab is a physical part, so it stops
  the light at its edge; `EdgeWalls::open()` reproduces the old open tube. The
  three fixtures that measure where the guided light *leaves* opt out
  explicitly, so milestone 1's numbers are reproduced unchanged.
- **The edge loss is its own bucket.** `TraceResult::edge` rather than mixing
  it into `absorbed`: an absorbing rim is a design feature of a real part, and
  a study that cannot separate it from coating absorption is measuring the
  wrong thing.
- **A polished wall is not a loss.** It refracts (out → `escaped`) or TIRs
  (stays guided), so its role is `Optical` and its bucket follows from the
  physics rather than the label.
- **`Table2D` clamps, like `Table1D`.** Zero outside would make an
  out-coupler switch off at the edge of its own footprint.
- **Sub-bin spreading is off by default.** Existing maps must not move; the
  option is a rendering choice of the study, not a physics change.
- **Not added: a rim for `CascadeBuilder`.** The brief asked for the slab; the
  cascade's faces are already unbounded in the guided direction and its tests
  rely on the leftover leaving through the top face. It is a two-line change if
  wanted.

## 6. Open problems

- **The rim costs intersections.** Pointed out in §4: the linear scan makes
  every extra surface visible. The seam now has an implementation (§7), but a
  seven-surface plate is *below* the crossover where a tree pays, so the rim of
  this fixture is still paid for in full. What §7 does buy is the cascade: 5.6×
  on 43 surfaces.
- **A wall hit is a wall hit, whatever the ray's energy.** No importance
  sampling at the rim; a roulette trace through a rimmed plate needs the same
  ray count as before.
- **`SeparableProfile` argument order.** The y factor is queried with the axes
  swapped, which is what makes 1-D factors work on both axes but is worth
  remembering when a 2-D factor is passed there.
- **The eyebox map has no footprint/area weighting.** Cloud-in-cell smooths a
  sparse map but does not make 25 rays into a converged one; the nine-point
  ratio remains the metric that tolerates a small count.
- **`taffeta-coatings --lib` was red while this milestone landed** (5 failing
  `lut_tests`, a concurrent worker's in-flight refactor of `lut.rs`). The
  waveguide suite does not depend on it at run time, but its integration tests
  do link it as a dev-dependency, so a broken `taffeta-coatings` blocks them —
  worth knowing, as in milestone 1 §8.

## 7. The broad phase: a bounding-volume hierarchy

§6 said `BroadPhase` was a seam with no implementation. It has one now:
`src/bvh.rs`, a binary BVH of world-space axis-aligned boxes, with the linear
scan kept as the reference and still the default.

### 7.1 Shape of the thing

```rust
Scene::build_bvh() -> &mut Self    // replace the search; last call before tracing
Scene::with_bvh() -> Self          // the same, builder form
Scene::use_linear_scan() -> &mut Self
Scene::set_broad_phase(Box<dyn BroadPhase>) -> &mut Self   // any search, in place
Scene::broad_phase() -> &dyn BroadPhase                    // + BroadPhase::name()
```

**A BVH, not a grid or a BSP.** A waveguide scene is the awkward case for a
uniform grid: the surfaces are large and overlap almost everywhere — the two
faces of a slab each span the whole plate, so every cell would hold both of them
*and* every mirror between them. A BVH splits where the centroids are dense and
leaves the overlapping plates in the same node, which is what the geometry
actually is. A BSP would do as well but needs a clipping pass per surface; boxes
need one interval test per axis. A surface-area heuristic would build a slightly
better tree than the median-of-centroids split used here, and is not worth it:
the tree is built once for tens of surfaces and is not the hot path.

The trait has two methods: `candidates` (ids that may be hit — a superset is
fine) and `nearest`, whose *default body* is "take the candidates, intersect
each, keep the closest". The scan implements the default; the hierarchy
overrides `nearest` so it can walk front to back and stop once nothing left can
win. Every implementation has to answer what the scan answers, so the scan is
both the reference and the fallback.

**The bounds.** `surface_bounds(&SceneSurface)` builds each surface's box from
its geometry, frame and aperture:

| Surface | Box | `BoundKind` |
|---|---|---|
| a plane over its aperture | the aperture's footprint in local (x, y), a slab `1e-9`·scale thick | `Flat` |
| a conic, asphere, freeform or Forbes | the hull of the sag sampled 33 × 33 over the footprint *inside* the aperture, widened by `1.5 × max‖∇z‖ × sample spacing` | `Sampled` |
| no aperture, or a shape undefined somewhere inside it | none — tested by every ray | `Unbounded` |

The frame's rotation is applied to the eight corners of the local box, which is
exact for an affine image of a box. The curved case is the one bound that is not
in closed form: no `Geometry` promises a curvature bound, so the margin is a
first-order estimate from the sampled `sag_gradient`, doubled when a sample has
no gradient at all (a cone's vertex). It is exact for a plane and generous for a
conic; `a_box_covers_the_sag_of_every_geometry_kind` re-checks every box against a
denser sample of the same surface (65 × 65 plus rim points, 133 078 points in
all) and refuses to pass one outside its box.

**Correctness before speed.** Three things make the hierarchy agree with the
scan rather than merely resemble it:

- the tie-break is `(t, id)` lexicographic, which is exactly what a scan over
  ascending ids with a strict `<` gives, so a coincident pair resolves to the
  lower id whichever order the tree visits them in;
- `t_min` is part of every box test — a box is pruned when its far side is
  behind `t_min`, and the entry parameter is floored at `t_min` — so the
  geometry's own root preference sees the same `t_min` as before;
- below `DEFAULT_MIN_SURFACES = 8`, and for a ray with a non-finite component,
  the hierarchy delegates to the plain loop, so nothing is guessed.

`Scene::push` drops the hierarchy and reverts to the scan. A tree indexes the
ids it was built from, and a scene that grows afterwards would otherwise answer
for a surface it never saw; silently doing the slow thing is the correct
failure. That is also why `SlabBuilder`/`CascadeBuilder` do *not* install one:
their callers routinely `push` a detector onto the result. Build it last:

```rust
let (mut plate, _) = expansion_plate_with_rim(efficiency, EdgeWalls::absorbing())?;
plate.scene.build_bvh();
let tracer = Tracer::new(&plate.scene, &config);
```

### 7.2 What it buys, and from what size

Release, 32 logical cores, `--test-threads=1`, best of five *interleaved* runs
(the two searches alternate and each keeps its own best, so a stretch of load is
not charged to whichever one ran second). Four fixtures, same rays both ways:

| Fixture | Surfaces | Rays | Interactions | Linear rays/s | BVH rays/s | BVH |
|---|---|---|---|---|---|---|
| `pupil_expansion` fixture | 3 | 50 000 | 670 000 | 2 497 241 | 2 395 485 | **0.96×** |
| rimmed plate (`side_walls`) | 7 | 50 000 | 720 000 | 1 855 563 | 1 755 476 | **0.95×** |
| 40-mirror `CascadeBuilder` cascade | 43 | 2 000 | 80 050 | 107 160 | 622 995 | **5.81×** |
| uncoated slab (`fresnel_slab`) | 2 | 20 000 | 188 416 | 3 052 130 | 2 794 897 | **0.92×** |

So the hierarchy is 4–8 % *slower* on the two-, three- and seven-surface
fixtures, and 5.8× faster on the cascade. The crossover, measured on cascades of
0 to 60 mirrors (3 to 63 surfaces) with the same ray generator:

| Surfaces | 3 | 5 | 8 | 9 | 10 | 11 | 12 | 13 | 21 | 33 | 63 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Linear rays/s | 1 891 313 | 1 273 885 | 1 382 361 | 1 518 219 | 1 333 096 | 1 182 872 | 1 029 725 | 962 402 | 429 135 | 183 284 | 50 635 |
| BVH rays/s | 1 903 553 | 1 310 273 | 1 640 958 | 1 603 078 | 1 570 516 | 1 434 172 | 1 405 811 | 1 507 992 | 1 054 111 | 797 660 | 446 828 |
| BVH | 1.01× | 1.03× | 1.19× | 1.06× | 1.18× | 1.21× | 1.37× | 1.57× | 2.46× | 4.35× | 8.82× |

Hence `DEFAULT_MIN_SURFACES = 8`: below it the scan is used, and the table above
is the justification; at and above it a tree is a small win that grows quickly.
Why the small scenes lose is worth stating: a plane intersection is cheap, a box
test is not free, and in a plate of three to seven surfaces the boxes overlap so
much that the tree visits nearly all of them anyway. The 12 % the four edge walls
cost in §4 (not reproducible on today's machine, see §7.5) is **not** recoverable
by a broad phase — a guided ray really is on a collision course with the wall it
is heading towards. What a broad phase recovers is the 33 of 40 mirrors a ray
never needs to intersect to find the nearest one, and that is the 5.8×.

The mechanism, directly: on the 43-surface cascade the scan offers 43 candidates
per ray and the hierarchy 4.4 on average
(`the_hierarchy_narrows_the_candidates_of_a_cascade`).

The scan's own code is unchanged except for one indirection: it now reaches the
surfaces through `Box<dyn BroadPhase>`, so the loop can no longer be inlined
into the tracer. On a bare query loop that costs about a quarter (5.4 M against
6.8 M queries/s); end to end it is inside the run-to-run spread — removing the
indirection by hand gave 1.91 Mrays/s against 1.94 Mrays/s on
`throughput_of_the_expansion_fixture`. That is why the scan keeps its own
`nearest`, with no candidate vector in the loop.

### 7.3 Decisions worth knowing

- **Default since 2026-12-11** (this was opt-in when first written). A scene
  is searched automatically: the scan below 8 surfaces, and a hierarchy built
  lazily (a `OnceLock`, so the first query on any rayon thread builds it once) at
  or above 8. `Scene::use_linear_scan` pins the reference, and `Scene::build_bvh`
  builds eagerly. The A/B in §7.2 sets both sides explicitly and is unaffected.
- **`Scene::push` invalidates.** A stale tree would answer for a surface it never
  saw. Under the automatic search `push` empties the cell and the next query
  rebuilds over the grown scene, so a detector pushed onto a built `Plate` is
  indexed with no extra call (`a_surface_pushed_after_the_build_is_indexed_by_a_rebuilt_tree`).
  A caller-installed search (`set_broad_phase`) is replaced by the automatic one.
  An explicit linear scan stays, because it indexes nothing.
- **The threshold is measured, not guessed.** 8 surfaces, from the table above.
- **A loose box is safe, a tight one is not.** Every uncertain case — no
  aperture, an undefined sag, no gradient anywhere, a non-finite ray — goes to
  the scan or to the always-test list. The only way this code can be wrong is a
  box smaller than its surface, which is what
  `a_box_covers_the_sag_of_every_geometry_kind` exists to prevent.
- **`LEAF_SIZE = 2`.** Two surfaces per leaf rather than four: on the cascade
  that is worth about 10 % (5.3× → 5.8×), because pruning then happens between
  two surfaces instead of four.

### 7.4 Not done

- **No SAH build.** Median-of-centroids is within a few percent on these scenes
  and a tenth of the code. A scene of hundreds of surfaces would be worth
  re-measuring.
- **No refit or incremental build.** A scene that grows rebuilds from scratch;
  that is one `build_bvh()` call and it is not on any hot path.
- **The sampled hull is not a proof.** A freeform with structure finer than the
  33 × 33 grid could in principle be bounded too tightly. The margin and the
  soundness test cover everything the crate can build today, and the linear scan
  is the escape hatch; a closed-form curvature bound on `Geometry` (in
  `taffeta-core`, out of scope here) would remove the caveat.
- **Leaves are not sorted by distance**, only the nodes are walked front to
  back: with `LEAF_SIZE = 2` there is nothing left to gain there.
- **The cascade's ray count is small** (2 000 rays, 80 050 interactions) because
  the deterministic tracer follows both branches of every mirror. The ratio was
  stable across five runs and agrees with the 43-surface row of the crossover
  table, which is measured independently.

### 7.5 Two numbers in this report that did not reproduce

Re-measuring on today's machine, with less load than when §4 was written:

```
open: 3 surfaces, 50000 rays, 670000 interactions in 26.626 ms = 1 877 857 rays/s
rim:  7 surfaces, 50000 rays, 720000 interactions in 26.721 ms = 1 871 215 rays/s
```

The four extra walls cost 0.3 % here, not the 12 % of §4, even though the rim
really does add 50 000 interactions (one per ray, as §4 says). The 12 % was load,
not geometry. The same applies to the absolute rates: milestone 1's 1.75 Mrays/s
for the expansion fixture now measures 1.95 Mrays/s with the code on the same
path. Only the ratios measured *within one run*, as in §7.2, are comparable.

## 8. Baseline, 2026-12-11 (commit `d0fc83c`)

The reference numbers to compare later runs against. Release, 32 logical cores,
`cargo test --release --workspace -- --include-ignored --nocapture
--test-threads=1`, three complete runs on a quiet machine. The runs agree within
about 5 %, so the middle value is quoted and the range is given where it is wider.
Uncoated faces are Fresnel interfaces and branch (commit `366b6e6`), so any
fixture with sub-critical hits on an uncoated face traces more interactions than
it did before that commit. The TIR-guided fixtures below are not affected.

| Fixture | Surfaces | Rays | Interactions | rays/s |
|---|---|---|---|---|
| `throughput_of_the_expansion_fixture` | 3 | 50 000 | 670 000 | 1 719 472 (1.59–1.74 M) |
| `side_walls`, open | 3 | 50 000 | 670 000 | 1 724 144 |
| `side_walls`, rimmed | 7 | 50 000 | 720 000 | 1 663 323 |
| `fresnel_slab` (uncoated, sub-critical) | 2 | 50 000 | 471 041 | 2 673 325 (2.55e7 rays·hits/s) |

The rim costs about 3 % today, which is between the 0.3 % of §7.5 and the 12 % of
§4. The order of magnitude is settled: a few percent, not a tenth.

Broad phase, scan against hierarchy forced on. In normal use the search is
automatic: the scan below `DEFAULT_MIN_SURFACES`, the hierarchy at or above it
(see §7.3).

| Fixture | Surfaces | Scan rays/s | BVH rays/s | BVH |
|---|---|---|---|---|
| expansion | 3 | 2 186 605 | 2 135 046 | 0.97–0.98× |
| rimmed plate | 7 | 1 703 357 | 1 569 908 | 0.90–0.95× |
| 40-mirror cascade | 43 | 98 617 | 556 499 | **5.37–5.70×** |
| fresnel slab | 2 | 2 716 284 | 2 540 005 | 0.91–0.94× |

The bare query loop costs 5.41 M queries/s through the `BroadPhase` seam against
6.56 M inline (1.21–1.22×), as in §7.2.

Polarized against scalar mode on the pupil-expansion plate (64 rays × 400 rounds,
2 504 interactions per round in both modes, up from 488 before uncoated faces
branched):

```text
scalar      91.8 ms   278 985 rays/s
polarized  254.9 ms   100 438 rays/s   2.72–2.99x
```

The ratio was 1.16× in the step-4b report when faces did not branch. Each
reflected child now carries its own field and accumulated transfer matrix, and
the plate's uncoated faces produce a child at every sub-critical hit.
