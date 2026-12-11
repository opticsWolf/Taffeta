# taffeta-waveguide — side walls, 2-D grading, sub-bin eyebox, broad phase

Second milestone for the waveguide engine. All edits are inside
`crates/taffeta-waveguide/` (`src`, `tests`, `docs`); nothing in
`taffeta-core`, `taffeta-seq`, `taffeta-coatings`, `taffeta-materials`,
`taffeta-io`, the root `Cargo.toml` or `Cargo.lock` was touched. No dependency
was added.

Verification on this machine:

```
cargo test -p taffeta-waveguide            → 117 passed, 0 failed (52 lib + 65 integration),
                                             7 ignored (the cost measurements)
cargo clippy -p taffeta-waveguide --all-targets → 0 warnings from this crate
cargo test --workspace                     → 731 passed, 0 failed (with the other
                                             workstreams' in-flight edits in the tree)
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

## 9. Performance pass, 2026-12-11 (commit `0963484` + the changes below)

W11 of `docs/plan-2026-12.md`. All edits stay inside `crates/taffeta-waveguide/`;
no dependency was added, nothing outside the crate was touched, and the crate
forbids `unsafe` throughout (which is why the allocation counter is a throwaway
harness rather than a test here, §9.1).

### 9.1 Profile first: allocations and where they came from

A `#[global_allocator]` that counts allocations, reallocations and bytes,
wrapped around the system allocator, run over the two fixtures: the
pupil-expansion plate (64 rays, 2 504 interactions per batch) and the uncoated
sub-critical slab of `tests/fresnel_slab.rs` (2 000 rays, 108 823 interactions).
Both are counted through the batch API (`Tracer::trace`, `Tracer::trace_polarized`)
after a warm-up, so the figures are what one batch of the cost tests pays. The
harness lives outside the repository only because `unsafe_code = "forbid"` is a
workspace lint and an `unsafe impl GlobalAlloc` cannot live in this crate's test
tree; it uses nothing the public API does not.

| Fixture, mode | Before: allocs / ray | bytes / ray | per interaction | After: allocs / ray | bytes / ray | per interaction |
|---|---|---|---|---|---|---|
| expansion, scalar | 50.6 | 16 814 | 1.294 allocs, 430 B | **5.3** | **1 918** | 0.134 allocs, 49 B |
| expansion, polarized | 13.5 | 53 623 | 0.346 allocs, 1 371 B | **6.1** | **4 118** | 0.156 allocs, 105 B |
| sub-critical slab, scalar | 64.7 | 22 945 | 1.189 allocs, 422 B | **1.8** | **561** | 0.034 allocs, 10 B |
| sub-critical slab, polarized | 11.3 | 74 145 | 0.208 allocs, 1 363 B | **1.8** | **1 970** | 0.034 allocs, 36 B |

Three allocations explained almost all of it.

1. **A branch list per hit.** The scalar loop went through `Surface::interact`,
   which builds a `Vec<Branch>` with capacity 2 on every call: one
   `malloc`/`free` of 80 bytes per interaction, 1 189–1 294 of them per
   thousand interactions. That is the whole of the scalar row.
2. **A pending stack grown per ray.** The polarized stack holds a
   `PolarizedPending` of 384 bytes and was a `vec![…]` per ray, so every ray
   paid for growth (1 312, 1 664, 2 048 … byte blocks) and every reallocation
   copied the live stack. The batch's `map_init` made it worse than it looks:
   rayon calls the init closure per job split, not per thread, so the buffers
   were rarely reused.
3. **A path vector per child.** Recording is off by default, but the pending
   item still carried a `Vec<PathStep>`, and a recording trace cloned the
   parent's vector into every child.

Bytes told the same story louder than allocations: 1 371 bytes of heap traffic
per polarized interaction against 430 in scalar mode, which is where the 2.7×
ratio came from rather than from arithmetic.

The arithmetic was measured separately, as a loop of the core calls one branch
makes (ns per call on this machine):

| core call | ns |
|---|---|
| `sp_basis` | 21.8 |
| `p_out` | 13.9 |
| `BranchAmplitudes::prt` (the two above plus the four outer products) | 69.2 |
| `Matrix3<Index> * Matrix3<Index>` | 46.8 |
| `Matrix3<Index> * Vector3<Index>` | 15.8 |
| `fresnel::amplitudes` | 37.8 |
| `fresnel::power` | 40.7 |

Measured one ray at a time, the polarized loop cost 1.76× the scalar one;
measured as a 64-ray batch over 32 threads it cost 2.72–2.99×. The gap between
those two numbers is the heap, not the optics — which is what the rewrite
targets.

### 9.2 What changed

- `src/trace.rs`, **per-thread buffers.** A `LoopScratch` (`candidates`,
  `branches`, `outgoing`, `children`, `pending`, `polarized`, `paths`) lives in
  a `thread_local!` and is cleared between rays, so a thread allocates for the
  tree it explores and not once per ray. `trace_one` and
  `trace_one_polarized` use it too, so a loop over rays allocates nothing after
  the first.
- `src/trace.rs`, **paths as an arena.** A recorded path is a chain of
  `PathNode { step, parent }` in one vector, and a pending item holds a
  `PathLink` (one `usize`) rather than a vector. `max_paths > 0` is still the
  only thing that records; a trace that does not record never touches the arena.
- `src/trace.rs`, **the scalar loop resolves its own interaction.** It builds
  the `Context` and calls the interaction into the reused branch list, then
  turns each branch into a `Ray` exactly as `Surface::interact` did. The index
  guard that call performs is repeated in the crate (`check_indices`) with the
  same message, so an undefined material is still an error and not NaN geometry.
- `src/trace.rs`, **a smaller pending item.** `PolarizedPending` lost its
  `state: Option<JonesVector>` (only the launch item ever had one, and it is
  now a local) and its `Vec<PathStep>`: 384 → 328 bytes. The field
  (`ComplexField`) and the accumulated operator (`Matrix3<Index>`) stay inline,
  as the plan asks.
- `src/trace.rs`, **no child buffer in deterministic mode.** The deterministic
  loop computes each branch and pushes it straight onto the stack, accumulating
  `carried` as it goes; only Russian roulette still collects the children,
  because its draw needs every child's power before one is followed.
- `src/bvh.rs`, **a box test per leaf member** (§9.4): a leaf is still entered
  as a union, but each surface's own box is tested before its intersection.
- `src/plate.rs`, **`CascadeBuilder::walls`** (§9.4).

### 9.3 Results

Release, `-- --ignored --nocapture --test-threads=1`, interleaved A/B where a
comparison is claimed, medians given with ranges. Each figure is at least three
complete runs; the polarized ratio and the three scalar fixtures each got six,
because the machine was shared (see the caveat below the listings).

| Target | Baseline (§8) | Goal | After | Met |
|---|---|---|---|---|
| Polarized / scalar, expansion plate | 2.72–2.99× | ≤ 1.8× | **1.62×** (1.57–1.96) | met; 1.5× stretch missed |
| Expansion fixture, scalar | 1.72 M rays/s | ≥ 1.65 M (+10 % aim) | **1.96 M** (1.55–2.02) | met (median +14 %) |
| `fresnel_slab`, scalar | 2.67 M rays/s | ≥ 2.6 M | **3.22 M** (2.78–3.43) | met (median +21 %) |
| 40-mirror cascade, default search | 556 k rays/s | ≥ 520 k | **593 k** (501–632) | met (median +7 %) |
| Cascade walls under the BVH | n/a | ≤ 5 % | ~~+2.1 %~~ **+7 to +17 %** after the review (§9.8) | **missed** |
| `cargo doc` warnings | 18 | 0 | 0 | yes |

The polarized cost test, three complete runs on a quiet machine, plus two more:

```text
load  9 %   scalar  77.4 ms  330 841 rays/s   polarized  121.5 ms  210 619 rays/s   1.57x
load 20 %   scalar  75.4 ms  339 705 rays/s   polarized  122.1 ms  209 617 rays/s   1.62x
load 22 %   scalar  73.5 ms  348 325 rays/s   polarized  117.1 ms  218 668 rays/s   1.59x
load  8 %   scalar  69.0 ms  371 243 rays/s   polarized  118.9 ms  215 283 rays/s   1.72x
load 12 %   scalar  64.9 ms  394 568 rays/s   polarized  127.0 ms  201 574 rays/s   1.96x
```

The scalar fixtures, median of six runs each (the `fresnel_slab` and
`expansion` lines are printed by the tests themselves, one line per run):

```text
expansion  50 000 rays, 670 000 interactions   1 555 849 … 2 015 406 rays/s, median 1.96 M
fresnel    50 000 rays, 471 041 interactions   2 779 075 … 3 431 167 rays/s, median 3.22 M
cascade    43 surf, 2 000 rays, 80 050 hits     500 776 …   632 231 rays/s, median 593 k
```

One caveat, stated as the bench protocol asks: this machine carried the other
three workstreams' benches while these ran, so the ranges are wide and two runs
were discarded outright (one descheduled the scalar half for five seconds and
one gave 0.43×, both unphysical). The five quietest runs are the table above;
their spread of 1.57–1.96× is the machine, not the code. The median, 1.62×, is
what the target asks about. The same comparison measured one ray at a time, with
no thread pool to walk — the honest floor of the mode — was 1.76× before the
rewrite and is 1.70–1.72× after it: the heap bought almost all of this, and what
is left is the per-branch physics of §9.7.

The scalar fixtures are printed by the tests the plan names
(`throughput_of_the_expansion_fixture` and the `tests/fresnel_slab.rs` cost
test); the cascade and its rim by
`cascade_walls::throughput_of_the_cascade_with_the_default_search` and
`cascade_walls::cost_of_the_cascade_walls_under_the_hierarchy`. Every claim
above is one grep-able line.

### 9.4 The cascade's rim, and what it cost

`CascadeBuilder::walls(EdgeWalls)` takes the same rim a slab takes, and both
builders now ask `EdgeWalls` for the surface, so a cascade's wall is the same
surface as a plate's: same outward normal, same medium on each side, same role
per behaviour (`Edge` for an absorbing or coated rim, `Optical` for a polished
one). `Cascade::walls` and `Cascade::wall(edge)` mirror `Plate`'s.

One deliberate difference: a cascade built without `walls` has **no** rim, where
a slab's default is absorbing. The cascade fixtures — and the 40-mirror numbers
in §8 and above — were measured with an open outline, and a cascade's mirrors
are embedded in a slab whose rim is outside the mirror ladder; turning a wall on
by default would have changed every existing cascade number rather than adding a
feature to it. The rustdoc says so at `CascadeBuilder::walls`.

The rim costs in two ways, and they are measured apart:

```text
cascade walls in the hierarchy (BVH): open 42 surf 1 477 833 rays/s, rimmed 46 surf 1 508 144 rays/s,
                                      walls cost +2.1 % (3 834 hits)
cascade walls, full rim: open 653 481 rays/s (48 180 hits, 48 ns/hit),
                         rimmed 450 545 rays/s (94 860 hits, 35 ns/hit), cost −31.1 % per ray, −26.3 % per hit
```

Five interleaved runs of the first line gave −2.8 %, +2.0 %, +2.1 %, +2.1 % and
+6.3 % (median +2.1 %); the second line ranged −31 % to −39 % per ray and
−18 % to −26 % per hit.

The hierarchy line is the one the 5 % target is about: with the beam kept on
the axis, the only difference between the two scenes is four more boxes in the
tree. It was 8.9 % worse before the leaf test (36.8 candidate surfaces per ray
against 33.8) because a wall's box spans the whole 170 mm of the cascade and
shared a leaf with a mirror: entering that leaf offered both to the query, and
the wall cost an intersection per ray for light that could never reach it.
Testing the surface's own box at the leaf — one slab test, §9.2 — brought the
candidate lists to 33.4 and 33.4 and the rim inside the target. The prune is
exact: a hit outside a surface's own box is outside its aperture, which
`consider` throws away anyway, and `tests/broad_phase.rs` keeps the tree and the
reference scan agreeing on the whole ledger, bit for bit, for every fixture it
carries.

The full rim, with the cutoff back at its default, is a different number: the
reflected quarter of every mirror really does fly into the outline, and an
absorbing wall stops it where an open one let it leave. Those interactions are
the physics of a rimmed part, not overhead, so the report quotes them per
interaction beside the per-ray figure.

### 9.5 Bit identity

`tests/ledger.rs` pins the five ledger buckets of five scalar fixtures — the
expansion plate and its rimmed twin, the sub-critical slab, the 40-mirror
cascade and the light pipe — and, for the polarized run, the resolved fields,
the accumulated 3×3 operators, the Stokes parameters of every detector hit and
each hit's energy and position. The digests were recorded from the tracer at
commit `0963484`, before the loop was touched, and the rewritten loop
reproduces every word of them. They are digests, not proofs: a failure says a
bit moved, not which one.

### 9.6 Doc warnings

`cargo doc -p taffeta-waveguide --no-deps` reported 18 warnings: 17 redundant
explicit link targets (`` [`Error`](error::Error) `` where `` [`Error`] `` already
resolves to the same item) and one unresolved `` [`LinearScan`] `` in `bvh.rs`.
All fixed; the count is 0.

### 9.7 What is left

The polarized loop now spends its time in the per-branch physics rather than on
the heap: 1.76× scalar one ray at a time, where a hit costs two branches'
`fresnel::amplitudes` + `fresnel::power` (`branch_amplitudes`), one `prt`
assembly, one matrix-vector and one matrix-matrix product. Three of those are
worth a Phase C look, and two are not this crate's to change:

- `Refractive::interact` computes the Fresnel powers to make its weights, and
  then `branch_amplitudes` computes both `fresnel::amplitudes` and
  `fresnel::power` again for each branch of the same hit: three power
  evaluations and two amplitude sets per two-branch hit, where one of each
  would do. That is `taffeta-core`.
- `BranchAmplitudes::prt` rebuilds the `(ŝ, p̂)` pair it is about to receive
  from the tracer (`sp_basis` and `p_out` again: about 36 ns of the 69). A
  core-side `prt` that takes the pair would remove the duplicate; doing it in
  this crate would mean copying the operator's formula.
- The accumulated operator is 144 of the 328 bytes of a pending item and one
  3×3 complex product per child. A chain arena would defer that product to the
  one state the result reports; it changes no arithmetic (the products happen
  in the same order), but it trades memory for a single walk of the chain and
  was not worth it here.

All three were taken in Phase C (C2) and all three paid: the polarized trace of
the expansion plate now runs **1.37×** scalar (from 1.71×), with the readout pair
carried along the beam as the sequential trace does. The numbers, the two ledger
digests that changed and why are in
`crates/taffeta-seq/docs/step-4b-part2-report.md` §9.

### 9.8 Review corrections (Phase B, 2026-12-11)

The coordinator re-ran every benchmark three times on a quiet machine, after all
four workstreams had landed. Two faults in `tests/cascade_walls.rs` were found
and fixed:

- **Worst run, not best.** Both comparisons kept `best = best.min(rate)` over
  *rates* (rays/s), so they kept the worst of five runs, not the best.
- **Wrong sign.** "walls cost" was printed as `rimmed / open − 1`, which is
  positive when the rimmed scene is *faster*. It is now `open / rimmed − 1`, so
  positive means the walls cost time.
- **Too short to measure.** The hierarchy comparison traced 1 500 rays at about
  2.5 hits each, about 2 ms a run. Repeated runs swung from −6 % to +12 %. It now
  traces 40 000 rays (102 684 hits, about 5 ms a run).

After the fix, three runs give **+16.8 %, +15.0 % and +6.7 %**. The four walls
cost the hierarchy 7–17 % on the cut cascade, so the ≤ 5 % target is **missed**.
The reason is the one §9.4 names: every wall's box spans the whole 170 mm
cascade, so the four wall boxes enclose every ray. The leaf test bounds the cost
to one box test per wall per ray, but on a trace of about 2.5 hits per ray, those
four extra box tests per query are a visible fraction. The full-rim line (default
cutoff, the walls really are hit) reads +54 to +60 % per ray, with −19 to −22 %
per hit: twice the interactions, each cheaper.

Phase C target: keep the walls out of the tree, as an "edge" list tested only
when the tree finds nothing nearer than the outline, or split each wall's box
along its length. Goal ≤ 5 % on the corrected test.

Other figures from the same review runs (three runs, median, range):

| Fixture | §8 baseline | §9.3 (worker) | Review |
|---|---|---|---|
| Expansion fixture, scalar | 1.72 M | 1.96 M | **2.36 M** (2.35–2.42) |
| `fresnel_slab`, scalar | 2.67 M | 3.22 M | **3.32 M** (3.18–3.41) |
| 40-mirror cascade, default search | 556 k | 593 k | **637 k** (609–655 k) |
| 40-mirror cascade, forced BVH vs scan | 5.37–5.70× | n/a | **6.95×** (6.85–6.99) |
| Polarized / scalar, expansion plate | 2.72–2.99× | 1.62× | **1.71×** (1.68–1.81) |
| Rimmed plate (7 surf), BVH vs scan | 0.90–0.95× | n/a | **1.15×** (1.14–1.18) |

The rimmed plate's tree now beats the scan (1.15×), where §8 had it at 0.90–0.95×.
That is the leaf box test. The default search still scans below 8 surfaces, so
this is not used by default. A lower threshold is a Phase C question.

Nothing else in the crate's own profile stands out: after the rewrite a batch
allocates 1.8–6.1 blocks per ray, all of them the `Vec`s a `TraceResult` owns
and returns.

## 10. Phase C (C1), 2026-12-11

The Phase C workstream for this crate: the cascade's walls off the tree, a
re-measured `DEFAULT_MIN_SURFACES`, and an eyebox-aware roulette draw. Measured
on the working tree at `26ce57d` plus the changes below. Release, 32 logical
cores, `--test-threads=1`, three complete runs, medians with ranges. Where two
readings disagree — parallel against one thread — both are quoted, because the
crate traces in parallel and the crossover reads differently on one core.

### 10.1 The cascade's walls leave the tree

§9.8 left this at +7 to +17 %: four walls whose boxes span the whole 170 mm
cascade, so every node above them is as large as the cascade, nothing below can be
pruned, and every query walks that arm. The obvious repairs were measured, not
guessed, on the cut trace of the corrected test with one thread (which is where a
per-query cost reads cleanly):

| Variant | Walls cost, one thread |
|---|---|
| walls indexed as they are | **+40.8 %** |
| each wall's box cut into 16 pieces along its length | **+24.4 %** |
| walls kept out of the tree | **−0.7 %** (median of 7 runs) |

Cutting the box helps and is not enough: 16 pieces is 64 items in a 42-surface
scene, and each piece still sits in a node whose box covers the whole plate in the
other two axes. Taking the walls out of the tree is what works, and it is one rule
rather than a special case for rims — **a box more than twice the scene's typical
box is not indexed**, where "typical" is the median of the boxes' longest extents,
so nothing in a scene of like-sized surfaces moves. Each such surface is one slab
test across itself (the plane decides the hit; the intersection asks the aperture
question anyway), taken after the tree walk against the hit in hand, so a ray that
cannot reach the wall pays two compares.

The comparison, interleaved and best of five per run, on the corrected
`cost_of_the_cascade_walls_under_the_hierarchy` (40 000 rays, 102 684 hits, the
same interaction count on both sides):

| Run | Open 42 surf, rays/s | Rimmed 46 surf, rays/s | Walls cost |
|---|---|---|---|
| 1 | 6 727 551 | 8 206 307 | −18.0 % |
| 2 | 7 985 466 | 8 144 483 | −2.0 % |
| 3 | 7 902 952 | 8 088 488 | −2.3 % |
| 4 | 8 297 722 | 8 173 106 | +1.5 % |
| median | | | **−2.2 %** |

The sign is the test's own: positive means the walls cost time. The four runs
straddle zero (−18.0 to +1.5 %, median −2.2 %) while the absolute rates move by
more than that between them, so what is left of the walls is smaller than the
run-to-run spread of the trace rather than a cost — **≤ 5 % met**, against the
+16.8 / +15.0 / +6.7 % of §9.8.
A negative reading is not the walls being free: the rimmed scene carries four more
slab tests per query, and its own tree is the open one's, node for node
(`a_rim_that_spans_the_scene_is_tested_outside_the_tree` asserts the counts are
equal). What is left is smaller than the spread.

The second line of the same test, the rim really being hit (default cutoff,
48 180 against 94 860 interactions), improves for the same reason:

| | §9.8 review | Now (three runs, median) |
|---|---|---|
| per ray | +54 to +60 % | **+12.5 %** (+11.5 to +14.6) |
| per hit | −19 to −22 % | **−42.9 %** (−41.8 to −43.4) |

Half the per-ray cost of a rim, and each interaction 43 % cheaper than the same
interaction in the open scene, because the rim no longer drags a scene-sized box
through the tree.

The 43-surface cascade with an eye on it, the default search: **645 k, 701 k and
684 k rays/s** (median 684 k) against the 637 k of §9.8 and the 520 k target.

### 10.2 The crossover, re-measured

`DEFAULT_MIN_SURFACES` was 8, set in §7 before the leaf box test. The leaf box
test is what changed the answer: a surface's own box is now tested before its
intersection, so a small scene gains from the tree too. Fresh table, cascades of 0
to 60 mirrors (3 to 63 surfaces) plus the real fixtures, interleaved scan against
tree on the same rays, two quiet-machine runs:

| Surfaces | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 15 | 17 | 21 | 25 | 33 | 43 | 63 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| BVH, parallel | 0.94–1.01 | 0.95–0.97 | 1.00–1.03 | 1.02–1.04 | 1.19–1.20 | 1.26–1.28 | 1.34–1.36 | 1.52 | 1.66 | 1.76–1.80 | 1.92–1.94 | 2.26–2.29 | 2.46–2.52 | 3.09–3.16 | 3.58–3.68 | 4.84–4.86 | 6.18–6.29 | 9.01–9.12 |
| BVH, one thread | 1.03–1.31 | 1.20 | 1.31 | 1.32 | 1.28–1.75 | 1.88 | 2.05 | 2.20 | 2.38 | 2.49 | 2.69 | 3.02 | 3.31 | 3.94 | 4.54 | 5.63 | 7.16 | 9.87 |

The fixtures, one thread: the expansion plate (3) 1.03–1.07, the rimmed plate (7)
1.13–1.33, the light pipe (3) 1.15, the spherical lens (3) 1.00, the fresnel slab
(2) 1.05.

`DEFAULT_MIN_SURFACES` is now **7**. On the parallel reading — the one that ships —
three and four surfaces lose (0.94–0.99, so the expansion fixture would lose 6 % on
the tree), five and six are level, and seven is the first size with the tree clearly
ahead in every run (1.12–1.20, which is the rimmed plate's own case, the 1.15 §9.8
already reported). That is the smallest threshold the table justifies, and it is
what the seven-surface rimmed plate was waiting for. One thread reads the crossover
lower — three surfaces level, four ahead by 1.20 — because a single core has the
whole cache; the default follows the parallel numbers.

### 10.3 Roulette importance sampling

The target was the same eyebox variance with a quarter of the rays. The draw is the
only thing that makes a roulette trace an estimate, so C1 removes the draws that
are not needed instead of trying to make them smarter. With
`TraceConfig::with_eyebox(detector)` set, a roulette trace looks one surface ahead
for each branch — the query that branch needed anyway — and sorts it four ways:

| Look-ahead says | What the branch gets |
|---|---|
| the next surface is the eyebox detector | **followed exactly**: a terminal delivery has no variance to sample, and it costs one branch, not a tree |
| the next surface is an absorbing edge wall | **booked as `edge`**: exactly what the deterministic trace books there, without tracing the branch to the wall |
| nothing is in front of it | **booked as `escaped`**: likewise |
| anything else | **drawn**, weight-proportionally, carrying what the drawn set was collectively worth |

Nothing is guessed: each row is what the deterministic trace does with that branch,
so the map stays unbiased and the ledger keeps closing per trace. Without an eyebox
the loop is the weight-proportional draw it always was (`eyebox: None` is the
default), so no existing roulette number changes.

The measurement, on the expansion fixture: 25 input rays, 64 seeds, one 5 × 1
eyebox map per run, variance taken across seeds and compared with the deterministic
map, which is exact for this fixture:

```text
roulette eyebox: 64 seeds x 25 rays, variance plain 2.608e-2 importance 1.238e-31,
                 rays for equal variance 0.0000 of the plain draw,
                 worst bin error 0.094 to 0.000
roulette nine-point ratio: deterministic 0.253820, plain 0.268994, importance 0.253820
```

| Target | Baseline | Goal | Result | Status |
|---|---|---|---|---|
| Rays for equal eyebox variance | 1× | ≤ 0.25× | ~0 — the map is exact, so no ray count reaches the plain draw's variance | met |
| Nine-point ratio against the deterministic map | plain 0.269 (6 % high) | 0.2538 | **0.2538**, exact | met |
| Unbiased: per-bin mean against the deterministic map | — | within its standard error | every bin within 4 standard errors, worst 0.000 | met |
| Deterministic mode | — | unchanged | unchanged; the `tests/ledger.rs` digests still match bit for bit | met |

The variance collapsing is the honest reading of this fixture rather than a trick
of the measurement: every branch of the expansion plate ends on the eyebox, at the
rim, or in nothing, so declaring the eyebox leaves nothing to draw for and the
trace becomes the deterministic one. Where a branch really is undetermined — two
diffraction orders that both stay in the plate — it is still drawn
weight-proportionally, and that half of the mode is unchanged.

The cost of the look-ahead, same rays, three runs:

```text
roulette cost: deterministic 311 k rays/s (335 hits), plain draw 809 k rays/s (174 hits),
               eyebox-aware 525 k rays/s (335 hits)
```

Medians: the plain draw 809 k (786–865 k), the eyebox-aware one 525 k (456–595 k),
the deterministic one 311 k (207–404 k). The eyebox draw costs 1.54× the plain one —
one extra query per branch — and lands at 0.65× the plain draw's rate, for a map
the plain draw cannot reach at any ray count. It is a different trade from the plain
draw's, not a faster one, and it is the one an eyebox study wants.

### 10.4 Tests added (5)

`tests/broad_phase.rs`:
- `a_rim_that_spans_the_scene_is_tested_outside_the_tree` — the four walls of a
  90 mm cascade are outside the tree, the tree's node count equals the open
  cascade's, a compact rim stays indexed, and a probe 0.1 mm from a wall still finds
  it.
- The exactness fixtures gain a rimmed cascade (27 surfaces), so both the
  tree-against-scan comparison and the ledger comparison run through the new path,
  at four `t_min` values.

`tests/cascade_walls.rs`:
- `a_roulette_trace_books_the_rim_without_tracing_the_wall` — with the eyebox
  declared, every bucket of a rimmed cascade's ledger equals the deterministic one.

`tests/roulette.rs`:
- `the_importance_draw_is_unbiased_and_quarter_the_variance_of_the_plain_one` —
  the variance study above, with both assertions.
- `the_plain_draw_is_unchanged_without_an_eyebox_and_still_unbiased` — the old
  draw, and its mean over 64 seeds.
- `cost_of_the_roulette_look_ahead` (ignored) — the cost line.

### 10.5 What is left

- **The wheel is not re-measured.** `LEAF_SIZE = 2` and the median-of-centroids
  split are as §7 left them. With the walls off the tree, a scene of like-sized
  surfaces between seven and twenty is where a surface-area heuristic would now
  show, and nothing measured here needed it.
- **The wide list is a list.** Four walls are four slab tests per query. The pairing
  that would make it one — a ray inside a convex outline leaves through exactly one
  face — needs the outline's faces to be known exactly, which the pads on the boxes
  are not. Ten or more spanning surfaces would want a small tree of their own.
- **The eyebox half of the roulette is scalar only.** The polarized roulette in
  `trace_polarized_with` still draws weight-proportionally; giving it the same
  look-ahead is a small change once the polarized frame work (Phase C, C2) settles.
- **Not every undetermined draw improves.** A branch that is neither a terminal
  delivery nor a dead end is still drawn by weight. An importance estimate from the
  eyebox geometry would sharpen that, at the cost of another query per branch, and
  was not worth it for the fixtures here.

## 11. Phase E (E2), 2026-12-11

The C1 claim — *the eyebox-aware draw reaches the plain draw's error in a quarter of
its time* — was unproven, because the fixture it was measured on is one whose every
branch the look-ahead can settle: 335 hits either way, so the "importance-sampled"
trace was the deterministic one. This is the measurement on a fixture where it is
not, and the polarized draw's own look-ahead.

Measured on the working tree at `4b848a5` plus the changes below. Release, 32
logical cores, three complete runs of
`cargo test --release -p taffeta-waveguide --test roulette_deep -- --ignored
--nocapture`, medians with ranges on the wall-clock columns. The error columns are
determined by the seeds and the rays, so they are identical in every run.

### 11.1 The fixture: a 30-bounce plate with a guided ghost order

`tests/roulette_deep.rs`. A 1.0 mm, n = 1.8 plate 96 mm long:

| part | what it is |
|---|---|
| in-coupler | 1 mm grating footprint at x = −42 mm on the bottom face, period 380 nm, order +1 at efficiency 1.0: the guided angle is 51.06°, so a face hit every 2.47 mm |
| out-coupler | the top face from −41 to 42 mm, order −1 graded from 2 % to 6 % along the footprint, **plus order −2 at 2 %** |
| rim | absorbing, so the guided leftover is `edge`, not `escaped` |
| eye | a detector 4 mm above the top face, 8 × 1 bins over the out-coupler footprint |
| input | 25 rays, one 5 × 5 pupil, 1 field, 1 wavelength, 0.04 of the flux each |

34 out-coupler hits per ray, which is what "deep" means here: the guided path alone
is 70 interactions. The second order is the deep branch. At the guided angle its
momentum does not fit in air, so the core's diffraction rule makes it a
total-internal-reflection order — it stays in the plate and travels back along the
ladder at the mirrored angle, where it out-couples nothing (its own orders are
evanescent) but is still traced, bounce by bounce, to the rim. The deterministic
trace follows it, and every ghost of it, and pays for all of it: **1 264 interactions
per ray**.

The look-ahead cannot settle that branch — its next surface is a face, not the
eyebox — so the eyebox-aware draw is a genuine sampler: it draws for the ghost and
follows only the terminal deliveries. 88.4 interactions per ray, **14× less than the
deterministic tree**, and the estimate still has a variance to measure, which is what
makes this fixture a benchmark rather than a repeat of §10.3.

The limits are the fixture's, not the tracer's defaults: `max_depth` 256 (the guided
path alone is 70 interactions, so the default 64 cuts the last third of the plate
away) and an energy cutoff of 1e-4, which is a design-study value. Neither prunes
anything the deterministic reference needs: the cutoff bucket is empty in every run.

### 11.2 Error against time

The reference is the deterministic map, exact for this fixture: 0.5495 of the input
delivered, nine-point ratio 0.550689. A row is a set of that many independent
batches of the same 25 rays, so its error is the error of an estimate over its rays
and its time is what the estimate cost. "Worst bin" and "rms" are the per-bin
relative error against the reference, over the bins holding at least 1 % of the map,
and the rms is weighted by the reference; "bias" is the worst per-bin deviation of
the row's mean in its own standard errors.

| scheme | batches | rays | time (ms) | hits/ray | worst bin | rms | nine-point | bias (se) |
|---|---|---|---|---|---|---|---|---|
| deterministic | 1 | 25 | 1.23 (1.21–1.40) | 1 264.0 | 0.00 % | 0.00 % | 0.550689 | — |
| plain draw | 1 | 25 | 0.25 (0.20–0.36) | 47.6 | 100.00 % | 55.58 % | 0.000000 | — |
| plain draw | 16 | 400 | 1.63 (1.35–1.73) | 43.6 | 18.80 % | 12.04 % | 0.542857 | 2.1 |
| plain draw | 64 | 1 600 | 5.09 (5.08–5.40) | 38.1 | 24.45 % | 10.92 % | 0.587302 | 2.1 |
| plain draw | 256 | 6 400 | 18.97 (18.71–19.81) | 52.8 | 14.56 % | 6.54 % | 0.602362 | 2.4 |
| eyebox-aware | 1 | 25 | 0.32 (0.30–0.37) | 88.4 | 22.55 % | 9.26 % | 0.458312 | — |
| eyebox-aware | 16 | 400 | 3.38 (3.25–4.07) | 98.2 | 5.90 % | 2.51 % | 0.513859 | 2.0 |
| eyebox-aware | 64 | 1 600 | 13.26 (12.59–13.32) | 84.8 | 2.90 % | 1.22 % | 0.529255 | 1.8 |
| eyebox-aware | 256 | 6 400 | 50.10 (48.33–52.15) | 105.1 | 0.61 % | 0.30 % | 0.545912 | 1.3 |

Both draws are estimates of the same map, and both means are it: the worst bias in
the table is 2.4 standard errors, and the four-decimal nine-point ratio walks from
0.000000 (one batch of the plain draw leaves a bin empty) to 0.602362 and 0.545912
against the reference's 0.550689.

Error against time is the middle column against the last: at 1 600 rays the plain
draw is 10.9 % off and the eyebox-aware one 1.2 % off, for 5.1 ms and 13.3 ms.

### 11.3 The target

**Met.** From the statistical test in the same file — 64 seeds × 9 rays per scheme,
the same rays and limits, variance taken per bin across seeds:

```text
deep plate, 64 batches x 9 rays: variance plain 6.152e-2 eyebox-aware 1.028e-3
(0.0167 of the rays), cost per ray 1.66x, time for equal error 0.0278 of the plain
draw, worst bin error 40.0 % to 2.6 %, worst bias 2.4 to 1.4 standard errors
```

The variance of an estimate falls as 1/rays, so 0.0167 of the variance is 0.0167 of
the rays for the same accuracy; a ray of the eyebox-aware draw costs 1.66 times a ray
of the plain one, so it is **0.028 of the plain draw's time for equal error** — the
1/36 the goal asked for a 1/4, with a 9× margin. The same ratio reads off the table
without a variance estimate: the eyebox-aware draw reaches an rms of 1.22 % in
13.3 ms, and the plain draw's 6.54 % at 6 400 rays is on its way there at
(6.54/1.22)² ≈ 29 times the rays, about 550 ms.

Both are asserted, not printed and hoped for, in
`the_look_ahead_keeps_a_draw_to_make_and_still_beats_the_plain_one_by_much_more_than_four`:
the variance ratio, the cost ratio, the time for equal error, and the two means
within four standard errors.

### 11.4 Why the look-ahead cannot explode instead

The look-ahead is one surface deep, and a branch it settles is one of three things: a
terminal delivery, an absorbing wall, or nothing in front of it. All three end there.
So the branches a roulette trace *follows* are bounded by the branch count of the hits
it draws for, and the cost per hit is O(branches), whatever the deterministic tree
does. The measurement is the proof of that shape: 1 264.0 hits per ray from the tree
against 88.4 from the draw on the same 25 rays, with the catalogue of branches the
look-ahead can settle being exactly the catalogue the deterministic trace terminates
on.

That is also why the coordinator's "bounded look-ahead" — a depth or branch budget
after which it draws — is **not** built: the loop it would bound does not exist. A
budget could only make a degenerate fixture cheaper at a variance cost, and §11.1 is
the fixture where the look-ahead has something to draw for.

### 11.5 The 40-mirror cascade: the fixture C1 measured, and why it is not the benchmark

The cascade of `tests/ledger.rs` — 40 partial mirrors at 45°, 0.25 a hit, with an eye
50 mm off its side — is deep and it is the fixture the plan named first. Measured on
200 rays: **9 800 hits deterministic, 9 800 eyebox-aware, 901 plain draw**. Both
followed schemes are 49.0 hits per ray, and the eyebox-aware map equals the
deterministic one to 1e-12, because every branch of that geometry either heads for
the eye or leaves the ladder: 8.9× the plain draw's cost for a map the plain draw
needs thousands of rays to reach, and no reason to prefer it to the deterministic
trace that costs the same.

| scheme | batches | rays | time (ms) | hits/ray | worst bin |
|---|---|---|---|---|---|
| deterministic | 1 | 200 | 0.43 (0.36–0.54) | 49.0 | 0.00 % |
| plain draw | 32 | 6 400 | 5.05 (5.03–5.54) | 4.3 | 7.27 % |
| eyebox-aware | 32 | 6 400 | 16.39 (16.37–16.76) | 49.0 | 0.00 % |

So it is a fixture where the look-ahead degenerates, exactly as the expansion plate
does, and the plate of §11.1 is the one that shows what the sampling is worth. The
plate's degeneracy without its ghost order is asserted too
(`where_every_branch_is_terminal_the_importance_draw_is_the_deterministic_map`): same
map, and the only branch the look-ahead settles without tracing is the one absorbing
rim hit each ray ends on.

### 11.6 Polarized roulette: the same look-ahead

`trace_polarized_with` now runs the scalar draw's look-ahead: one query per child, at
the child's own direction from the hit point, and

| look-ahead says | what the polarized child gets |
|---|---|
| the next surface is the eyebox | **followed exactly**, field, power and all: no renormalization, so its state is the state that arrived |
| an absorbing edge wall | **booked as `edge`**, in the field's own power |
| nothing in front of it | **booked as `escaped`** |
| anything else | **drawn** among the drawn children by field power, and the drawn one carries what they were collectively worth |

The expectation of the delivered Stokes vector stays the deterministic one: the
followed children deliver `wᵢuᵢ` each, and the drawn child's `W·u_j` with
`P(j) = w_j/W` sums to `Σwᵢuᵢ`. Nothing is renormalized that was followed, which is
the only change that could have biased the state.

Two things are pinned rather than argued:

- **The plain draw is bit for bit what it was.** `TraceConfig::eyebox` stays `None`
  by default, and with no eyebox every child is `Worth::Draw`, the pick is the same
  arithmetic over the same children in the same order, and the renormalization target
  `full − 0 − 0` is `full`. `the_plain_polarized_draw_is_the_one_the_look_ahead_had_to_leave_alone`
  folds four words of two states of the expansion plate — fields, operators, the
  readout pairs, the ledger, the hit Stokes — and pins them. The values were produced
  by a copy of the committed tree with the look-ahead absent, so what the test
  measures is the look-ahead's absence, not the pin's convenience.
- **The Stokes parameters are unbiased.** `the_polarized_look_ahead_is_unbiased_in_the_stokes_parameters`,
  on the deep plate of §11.1, one coherent state, 64 seeds × 9 rays: the energy
  total and each of `S₀..S₃` over the map are the deterministic ones within four
  standard errors, worst deviation 3.0 % of the exact value. Its variance falls the
  same way the scalar one does:

```text
polarized deep plate, 64 seeds x 9 rays: variance plain 8.853e-3 eyebox-aware
1.700e-4, rays for equal variance 0.0192, worst total deviation 0.030 of the exact
```

### 11.7 A defect found on the way: a grating's order was given Fresnel amplitudes

The polarized ledger on the *existing* expansion plate did not close, and had not
since the polarization work: it booked **1.3556 of an input of 1.0000** at η = 0.3,
and 1.0474 at η = 0.04 — the excess is one η per out-coupler hit, and it is in the
committed tree at `4b848a5` (verified against a clean export of it, not inferred from
this one).

The cause is one word of dispatch. `SlabBuilder` puts a grating region on a face as a
[`Regional`](../src/grating.rs) set, and `Regional` answers
`InteractionKind::Composite` for the whole face — correctly, it *is* both a grating
and a bare interface. `trace_polarized_with` asked the **face** for its kind and
handed that to `branch_amplitudes`, which treats every branch of a non-diffractive
interaction as an interface branch. So the guided order 0 of the out-coupler — a
total internal reflection carrying `1 − η` — was given the bare interface's coherent
amplitudes, `|r_s| = |r_p| = 1`: its power was `1·E` instead of `(1 − η)·E`, and the
`η·E` of the delivered order was booked on top of it. The delivered map was right by
luck — the delivered order's own amplitudes come from the scalar path — while the
guided energy it left behind was `1/η` too large.

The fix is one door on the trait and two overrides:

- `Interaction::kind_at(&self, point) -> InteractionKind` in `taffeta-core`, defaulting
  to `kind()`; `Coated` and the waveguide's `Regional` delegate it, so a regional
  face answers with the kind of the *region the hit fell in*;
- `trace_polarized_with` asks `kind_at(&hit.local.point)` (3 lines of `taffeta-core`
  and 9 of `taffeta-waveguide`, all additive).

The polarized ledger on that fixture now closes to 1e-15 (1.000000 of 1.000000), the
interaction count is unchanged at 776, and the polarized digests moved: all five
words of `tests/ledger.rs`'s polarized fixture and both states of the new plain-draw
digest, with the reason recorded next to them. The scalar digests — the bit-identity
the plan protects — are unchanged, and every other test in the crate passes against
its pinned numbers. The model has no grating phase model, so an order that rides the
interface by total internal reflection carries its efficiency with no TIR phase; that
is what `branch_amplitudes` documents it as doing, and this is the first trace that
does it.

### 11.8 Tests added (6, one ignored)

`tests/roulette_deep.rs` (5):
- `the_look_ahead_keeps_a_draw_to_make_and_still_beats_the_plain_one_by_much_more_than_four` — §11.3, both means unbiased, the tree 8× the draw, the time for equal error ≤ 1/4.
- `where_every_branch_is_terminal_the_importance_draw_is_the_deterministic_map` — the plate without its ghost order: the map to 1e-12, and the only settled branch the rim.
- `on_the_cascade_the_look_ahead_follows_every_branch_too` — §11.5: equal hits, the same map, the plain draw 8.9× cheaper and 7 % off at 6 400 rays.
- `the_polarized_look_ahead_is_unbiased_in_the_stokes_parameters` — §11.6.
- `error_against_time_on_the_deep_fixture` (ignored) — the two tables above.

`tests/polarized.rs` (1):
- `the_plain_polarized_draw_is_the_one_the_look_ahead_had_to_leave_alone` — §11.6's pin.

`tests/ledger.rs` re-pins one digest (§11.7). The crate is 127 tests, 52 of them unit
tests; `cargo test -p taffeta-waveguide` passes with clippy and `cargo doc` at zero
warnings, and `cargo test --workspace` passes with the other workstreams' in-flight
edits in the tree.

### 11.9 What is left

- **The deterministic trace still wins this fixture in absolute time**, and the
  report should say so plainly: it is exact from one 25-ray batch in 1.23 ms, while
  the eyebox-aware draw needs 13.3 ms to get to 1.2 % and 50 ms to 0.3 %. What the
  target measured is the draw against the *plain draw*, which is what "rays for equal
  variance" has always meant; a routine should use the deterministic trace until its
  tree is unaffordable per ray, and 1 264 hits per ray is affordable. This fixture is
  the largest tree a 34-bounce plate reaches under the crate's cutoff: a ghost order
  of 5 % or 10 % instead of 2 % costs the same 1 264 hits per ray, because a backward
  ghost meets only evanescent orders and dies at the rim, and at 20 % the cutoff
  prunes it back to 652. A stronger deep branch needs a grating that can hand a
  backward beam its momentum back — a fold region with the opposite vector — which is
  the next fixture to build, not this one.
- **The look-ahead is still one surface deep.** Two surfaces deep would settle a
  delivery behind a cover face, which is a design with an extra surface between the
  out-coupler and the eye; nothing measured here has one.
- **Polarized roulette is scalar-led.** The look-ahead is the scalar one, applied to
  field powers; an importance draw by the Stokes geometry itself — where the eyebox's
  own polarization matters — is not attempted.

## 12. Phase F (F1): the polarized half of the tracer, 2026-12-11

The polarized trace's per-hit overhead was the same 146 ns the sequential engine
was paying (`taffeta-seq`'s `MILESTONE.md` §12 profiles it stage by stage); this
crate's half of the fix is three doors in `src/trace.rs`.

### 12.1 What changed

- **`Handed::of` builds the branch's operator with `prt_diagonal_with`** instead of
  `prt_with`. A branch's operator is diagonal — one amplitude per channel — so the
  two `ŝ → p̂` and `p̂ → ŝ` terms of the 3×3 are known zeros, and both products that
  only they needed are skipped.
- **`sp_basis_of_unit`** for the hit's own `(ŝ, p̂_in)`, and **`p_out_of_unit`** for
  the branch's `p̂_out`. `item.ray.direction` is unit (it came through `Ray::new`)
  and `Hit::normal` is documented unit, so the three divisions by a length of one
  were a renormalization of something already normalized. The same two doors are
  what the sequential loop now uses.
- Nothing else in the polarized loop changed: the field is still `matrix * incident`
  (not the fused form the sequential engine uses, which would move the bits and is
  why the digests below survive), the PRT chain is still the lazy linked list of
  `push_prt`/`recorded_prt`, and the scratch buffers are the same.

### 12.2 Numbers

**The protocol's bench** (`the_cost_of_a_polarized_waveguide_trace_against_a_scalar_one`,
eight runs): **1.38× median**, range 1.32–1.58, against 1.60× median (1.37–1.67) for
the eight runs of the Phase E/D review. The scalar rate it reports moved 421–555 k
rays/s across those eight runs, and the polarized 311–364 k, so the machine was
loaded for part of them and the spread is the load, not the change.

**Single-threaded, which is the honest A/B for a ray-parallel bench** (the same
test with `RAYON_NUM_THREADS=1`, three runs each, the two trees built side by side):

| | Before F1 | After F1 |
|---|---|---|
| scalar | 397.1, 388.4, 394.0 ms | 387.8, 392.4, 404.8 ms |
| polarized | 580.6, 578.3, 582.6 ms | **542.1, 541.6, 541.9 ms** |
| ratio | 1.48 median (1.46–1.49) | **1.38 median (1.34–1.42)** |

Per hit, with the 2 504 interactions per round of 64 rays: the polarized trace went
from 120 ns per interaction more than the scalar one to 96 ns — 24 ns a hit, a fifth
of the overhead. The sequential engine took the same 39 ns per hit and had two more
things to remove (its 3×3 accumulation and the field's matrix product), which is why
its ratio moved further.

Target: ≤ 1.50×, from 1.60×. **Met** by the protocol bench (1.38× median) and by the
single-threaded A/B (1.38× median).

### 12.3 The bits

None of the three doors changes a result *except* the two that stop renormalizing a
unit vector, which moves the last bits of a basis by round-off. The pinned digests
say so: `tests/ledger.rs`'s five buckets and `tests/polarized.rs`'s
`the_plain_polarized_draw_is_the_one_the_look_ahead_had_to_leave_alone` (the fields,
the operators and the pairs of the plain draw, bit for bit) pass unchanged, as does
every other test in the crate — 127 tests, 0 failed.

### 12.4 Tests

No new test: the change is inside the polarized loop's own arithmetic and the
existing pinned digests are the test. The two doors themselves are covered in
`taffeta-core` (`polarization::tests::the_unit_doors_agree_with_the_general_ones`,
`polarization::transfer::tests::the_diagonal_and_fused_doors_are_the_general_one_to_round_off`).
`cargo clippy -p taffeta-waveguide --all-targets` and `cargo doc -p taffeta-waveguide`
are both at 0 warnings.

Files: `src/trace.rs` (`Handed::of`, and the two basis lines of
`trace_polarized_with`), and this section.

## 13. Phase F (F3): roulette on a 2-D expander, 2026-12-11

The Phase E review left F3 with one question. The deep plate of §11 proves the
look-ahead beats the plain draw by 1/36 of its time, but the deterministic trace
is still exact on it in 1.2 ms, because 34 bounces make about one surviving
branch per hit. Roulette only matters where branching *multiplies*. This is the
fixture that multiplies it — a fold grating on the plate, splitting the guided
beam two ways at every hit — and the measurement of all three schemes on it.

The short answer, stated up front because it is the finding: **the first target
misses, and it cannot be met at the default cutoff.** The deterministic tree is
bounded by the cutoff itself — a followed branch carries at least `1e-4` of the
input, so the tree has at most `1/cutoff = 1e4` interactions per ray — while a
drawn estimate of an 8-bin map needs about `10^2` rays per percent of RMS. The
eyebox-aware draw is a good instrument here (it reaches 1 % RMS in 5.4 ms against
the plain draw's 423 ms, 78×) and it is not cheaper than the exact trace (it is
4.6× more expensive). §13.5 is the arithmetic, §13.6 is the sweep that shows the
fixture is not one contrived point.

Measured on the working tree at `86e7533` plus `tests/roulette_expander.rs`.
Release, 32 logical cores, `--test-threads=1`, three complete runs of
`cargo test --release -p taffeta-waveguide --test roulette_expander -- --ignored
--nocapture`, medians with ranges on the wall-clock columns. The error columns are
fixed by the seeds and the rays, so they repeat exactly in every run. The machine
was shared with the other Phase F workers: one further run read 2–5× high on every
row and was discarded under the protocol's "runs disagreeing by more than 10 % mean
loaded", and the three reported runs agree within 10 % on every row.

### 13.1 The fixture: in-coupler, fold and out-coupler on one plate

`tests/roulette_expander.rs`. A 1.0 mm, n = 1.8 plate 90 mm long and 30 mm tall,
λ = 532 nm:

| part | what it is |
|---|---|
| in-coupler | 1 mm footprint on the bottom face at x = −42 mm, period 380 nm along x, order +1 at 1.0, so the guided in-plane momentum is `n sin θ = λ/Λ = 1.4`: θ = 51.06° inside the plate, and the beam meets a face every 2.475 mm |
| fold grating | the top face from x = −41 to −22 mm — 8 face hits on the first pass — grating vector along y, period 665 nm (`λ/Λ = 0.8`), orders ±1 at **0.5 %** each. Both stay in the plate, since `√(1.4² + 0.8²) = 1.61 < 1.8`, so the core's diffraction rule makes each a total-internal-reflection branch: one hit, three guided branches (order 0 keeps 99 %) |
| out-coupler | the top face from x = −21 to 42 mm — 26 hits on the ladder — period 380 nm along x, order −1 graded 2 % → 6 % for the delivery, order −2 at **1.0 %** for the guided ghost (its in-plane momentum, −1.4, fits the plate and not the air, so it goes back along the ladder and re-enters the fold region) |
| rim | absorbing, so the guided leftover is `edge` |
| eye | a detector 5 mm above the top face over the out-coupler footprint, `8 × 1` bins across it |
| input | 25 rays, one 5 × 5 pupil, 1 field, 1 wavelength, 0.04 of the flux each |
| limits | cutoff `1e-4`, `max_depth` 256 |

The efficiencies are the ones a diffractive waveguide uses, at the weak end: the
fold turns 1 % of the guided power per hit into the two in-plane orders, so a
beam crossing the 8-hit footprint turns about 8 % of its power per pass, and the
out-coupler takes 2–6 % a hit with a 1 % guided ghost. That is deliberately a
*weak* fold: §13.6 shows what a stronger one does, and it makes the answer worse
for roulette, not better.

### 13.2 Branch counts per ray

Interactions per ray, which is the size of the trace: every interaction is one
branch that was followed. 25 rays, cutoff `1e-4` unless stated:

| scheme | interactions per ray | deepest branch | deliveries per ray |
|---|---|---|---|
| deterministic | **1 425.4** | 135 | 25.6 |
| deterministic, cutoff 1e-6 | 3 557.8 | — | 25.6 |
| deterministic, cutoff 1e-7 | 7 145.3 | — | 25.6 |
| deterministic, cutoff 1e-8 | 8 113.7 | — | 25.6 |
| plain draw | 57.2 | — | 0.4 |
| eyebox-aware | 93.1 | — | 21.6 |

The fold really multiplies: the deterministic tree is **15.5×** the path the
eyebox-aware draw follows and 25× the plain draw's. The last two rows are the
reading of §11.4 on this fixture — the draw follows one chain per hit and takes
the deliveries out of it, so its cost is a path, not a tree.

### 13.3 Error against time

The reference is the deterministic map at a cutoff a hundred times finer, `1e-6`:
at `1e-7` the same run produces **exactly** the same map (0.00e0 % RMS, the extra
branches deliver nothing), so that map is the converged one. It matters, because
the default cutoff's own map is *not* exact — see §13.4 — and a sampler cannot
converge to a map that is itself 1 % off. Rows are `batches × 25` rays of one
fixture, so a row's error is the error of an estimate over its rays and its time
is what that estimate cost, best of that row's passes. "worst bin" and "rms" are
per-bin relative errors against the reference over the bins holding at least 1 %
of the map, the rms weighted by the reference; "bias" is the worst per-bin
deviation of the row's mean in its own standard errors.

| scheme | batches | rays | time (ms) | hits/ray | worst bin | rms | nine-point | bias (se) |
|---|---|---|---|---|---|---|---|---|
| deterministic 1e-4 | 1 | 25 | 1.13 (1.13–1.15) | 1 425.4 | 2.50 % | 1.00 % | 0.838703 | — |
| deterministic 1e-6 | 1 | 25 | 2.55 (2.55–2.63) | 3 557.8 | 0.00 % | 0.00 % | 0.833717 | — |
| deterministic 1e-7 | 1 | 25 | 5.10 (5.00–5.20) | 7 145.3 | 0.00 % | 0.00 % | 0.833717 | — |
| deterministic 1e-8 | 1 | 25 | 6.15 (6.13–7.09) | 8 113.7 | 0.11 % | 0.10 % | 0.833726 | — |
| plain draw | 1 | 25 | 0.14 (0.12–0.16) | 57.2 | 116.69 % | 86.91 % | 0.333333 | — |
| plain draw | 16 | 400 | 1.27 (1.26–1.60) | 57.3 | 24.90 % | 12.72 % | 0.769231 | 1.4 |
| plain draw | 64 | 1 600 | 4.58 (4.34–4.93) | 51.9 | 14.58 % | 9.59 % | 0.658120 | 1.8 |
| plain draw | 256 | 6 400 | 18.97 (18.53–19.46) | 54.5 | 8.24 % | 4.63 % | 0.752887 | 1.6 |
| eyebox-aware | 1 | 25 | 0.26 (0.22–0.33) | 93.1 | 9.90 % | 4.55 % | 0.778472 | — |
| eyebox-aware | 16 | 400 | 2.82 (2.65–2.92) | 98.3 | 1.62 % | 0.93 % | 0.835458 | 0.7 |
| eyebox-aware | 64 | 1 600 | 11.01 (10.79–11.05) | 87.3 | 1.15 % | 0.64 % | 0.834062 | 1.0 |
| eyebox-aware | 256 | 6 400 | 42.29 (40.68–43.65) | 89.2 | 0.81 % | 0.34 % | 0.838860 | 1.1 |

Both draws are unbiased estimates of the reference — the worst bias in the table
is 1.8 standard errors — and the eyebox-aware one is the better estimate at every
ray count: 4.55 % against 86.91 % from one batch, 0.34 % against 4.63 % from 256.
The nine-point ratio says the same thing more bluntly: a single plain batch leaves
bins empty (0.333 — two of eight), while the eyebox-aware draw lands on 0.778 and
converges to the reference's 0.8389.

The ledger, per scheme at the default cutoff, so the map's budget is on the page
beside its error:

```text
ledger deterministic : delivered 0.527799 | edge 0.313330 | escaped 0.134191 | cutoff 2.468e-2 | 1425.4 interactions per ray | 25.6 deliveries per ray
ledger plain draw    : delivered 0.440000 | edge 0.400000 | escaped 0.160000 | cutoff 0.000e0  |   57.2 interactions per ray |  0.4 deliveries per ray
ledger eyebox-aware  : delivered 0.546876 | edge 0.364105 | escaped 0.089019 | cutoff 0.000e0  |   93.1 interactions per ray | 21.6 deliveries per ray
```

Two things in it are the story. The deterministic trace books **2.47 % of the
input as cutoff** — branches it dropped at `1e-4` — and those branches would have
delivered, which is why its map is 1 % off the converged one. Both draws book
none: the drawn branch carries the whole undelivered energy, so it is never
pruned, and a roulette trace with a declared eyebox estimates the *unpruned* map.

### 13.4 The target

Three runs, medians with ranges. A drawn scheme's error falls as `1/√batches`, so
"batches for 1 % RMS" is its 256-batch error rescaled — `(e₁/0.01)²` with `e₁` the
error of one batch — and "time for 1 %" is that many batches at the best measured
batch time.

| row | one batch (ms) | hits/ray | one-batch rms | batches for 1 % rms | time for 1 % rms (ms) |
|---|---|---|---|---|---|
| deterministic | 1.16 (1.07–1.17) | 1 425.4 | exact at its cutoff (1.00 % from the converged map) | — | 1.16 |
| plain draw | 0.08 (0.07–0.08) | 54.5 | 74.04 % | 5 481 | 423 (373–445) |
| eyebox-aware | 0.19 (0.17–0.19) | 89.2 | 5.39 % | 29 | 5.4 (4.8–5.4) |

| Target | Goal | Result | Status |
|---|---|---|---|
| Deterministic trace vs the eyebox-aware draw, at 1 % RMS | deterministic ≥ 10× the draw's time | deterministic 1.16 ms against 5.4 ms: the deterministic trace is **4.6× faster** (4.5–4.6 across runs) | **missed**, by 46× |
| Eyebox-aware draw vs the plain draw, at equal error | eyebox-aware ≤ ¼ of the plain draw's time | 5.4 ms against 423 ms: **78×** faster (78–83) | met |
| Unbiasedness, scalar | mean matches the converged map | worst bias 1.8 standard errors over 256 batches | met |
| Unbiasedness, polarized (Stokes) | the same, `S₀..S₃` | within 0.9 standard errors, worst deviation 0.18 % of the exact | met |
| The tree multiplies | deterministic ≫ drawn path | 15.5× the eyebox-aware path, 1 425.4 against 93.1 hits/ray | met |

### 13.5 Why the target cannot be met at the default cutoff

The gap is not the fixture, it is the cutoff, and it is an inequality rather than
a measurement.

1. **A followed branch carries at least the cutoff.** Every ray enters with
   energy 1 and nothing creates energy, so a trace that prunes at `1e-4` can
   follow at most `1/1e-4 = 10^4` branches per ray, however the scene is built.
   Measured here: 1 425 per ray at `1e-4`. Lowering the cutoff does not unlock
   much either — the tree saturates at **8 114** per ray by `1e-8`, because the
   geometry then ends the branches (rim, escape, delivery) before the cutoff does.
   So the deterministic trace costs between 1 and 7 ms for this 25-ray map, and no
   fixture of any plausibility reaches the `10^5` interactions per ray the target
   would need.
2. **A drawn estimate needs rays, not interactions.** One 25-ray batch of the
   eyebox-aware draw is 5.39 % RMS, because a ray deposits into the map about
   **21.6 times** (the deterministic trace: 25.6) and an 8-bin map built from ~22
   deposits is a ~5 % estimate whatever produced it. 1 % therefore needs 29
   batches — 725 rays — and a drawn ray costs what its path costs: 93
   interactions, one look-ahead query per branch, 0.19 ms a batch.
3. **The two put together.** Ten times the deterministic trace would be
   `10 × 29 × 89 ≈ 2.6 × 10^4` interactions per ray. The cutoff allows `10^4` and
   this geometry allows `8 × 10^3`. The target is therefore short by a factor of
   three *in the best case the cutoff permits*, and by 4.6× on the fixture
   actually built.

The honest reading of the fixture is that the cutoff is doing the roulette's job.
The branches a draw would have to sample are exactly the ones the cutoff already
discards, and it discards them for free. Roulette pays off against *roulette* —
the plain draw, with its five-thousand batches of wasted rays — not against a
pruned tree.

### 13.6 The sweep: one point of a family, and not the kindest one

`fold_efficiency_sweep` is the same plate at three fold efficiencies and two ghost
orders, so the numbers above can be read as one point of a family. Three runs,
medians (ranges on the two time columns); the structural columns (hits, errors,
batch counts) are fixed by the configuration and do not depend on timing.

| fold η | ghost | tree hits/ray | 1e-4 map vs converged | cutoff bucket | one-batch aware rms | batches for 1 % | deterministic ms | eyebox-aware 1 % ms | ratio (deterministic advantage) |
|---|---|---|---|---|---|---|---|---|---|
| 0.5 % | 1.0 % | 1 425 | 1.00 % | 2.47e-2 | 5.39 % | 29 | 1.12 (1.12–1.62) | 5.5 (5.0–7.2) | **4.5×** |
| 0.5 % | 2.0 % | 1 429 | 1.06 % | 3.53e-2 | 6.43 % | 41 | 1.16 (1.16–2.12) | 11.8 (7.7–11.9) | 5.9× |
| 1.0 % | 1.0 % | 1 368 | 2.01 % | 5.13e-2 | 10.46 % | 109 | 1.15 (1.15–2.24) | 28.9 (19.3–32.3) | 14.4× |
| 1.0 % | 2.0 % | 1 429 | 2.14 % | 6.64e-2 | 10.71 % | 115 | 1.16 (1.16–2.14) | 23.9 (21.0–25.8) | 18.2× |
| 2.0 % | 1.0 % | 1 191 | 4.08 % | 9.99e-2 | 22.40 % | 502 | 0.96 (0.92–2.03) | 93.1 (85.9–116.8) | 89.7× |
| 2.0 % | 2.0 % | 1 424 | 4.34 % | 1.22e-1 | 24.61 % | 606 | 1.13 (1.08–2.13) | 120.7 (113.7–154.8) | 101.0× |

The row the workstream asked for is the first one, and it is the *kindest* to
roulette: a stronger fold grows the tree only to ~1 400 hits — the cutoff caps it —
while the draw's error grows faster, because more of the tree is undetermined and
more energy is pruned (2.5 % → 12 % of the input). Every step to a strong fold
only widens the deterministic trace's lead.

### 13.7 Where the roulette does win

Not at the default cutoff, and only just at the finest one this geometry supports.
The table of §13.3 is the measurement of when the trade changes:

| cutoff | deterministic (ms) | its map vs converged | eyebox-aware 1 % RMS (ms) |
|---|---|---|---|
| 1e-4 | 1.13 | 1.00 % | 5.4 |
| 1e-6 | 2.55 | exact (reference) | 5.4 |
| 1e-7 | 5.10 | exact | 5.4 |
| 1e-8 | 6.15 | 0.10 % | 5.4 |

A draw's cost is only the cutoff's business through the reference it is judged
against; the exact trace's cost explodes with it. Here the crossover is at `1e-8`,
where the exact trace (6.15 ms) is 1.1× the drawn estimate's 5.4 ms — the margin is
thin because the geometry, not the cutoff, becomes the limit first. A study that
needs a cutoff the geometry cannot saturate (more bounces on a thinner plate, more
orders, a bigger plate) is where a drawn estimate at 5 ms beats an exact trace at
10 ms and more, and that is the criterion to reach for rather than the cutoff's
name.

### 13.8 Tests added (6, three of them ignored)

`tests/roulette_expander.rs`:

- `the_plate_is_a_two_dimensional_expander` — the grating arithmetic from the
  geometry alone (guided angle 51.06°, a face hit every 2.4749 mm, 8 fold hits and
  26 out-coupler hits on the ladder, the fold order's 1.61 momentum inside the
  plate's 1.8 and outside the air's 1.0), then the trace: 1 425 interactions per
  ray against the draw's 93, a deepest branch of 135.
- `the_scalar_roulette_mean_is_the_converged_map` — 64 seeds × 3 rays, both draws
  within four standard errors of the converged map on every bin, and the
  eyebox-aware mean 45× closer than the plain draw's on the same rays.
- `the_polarized_roulette_mean_is_the_converged_map_in_the_stokes_parameters` —
  the same for the delivered energy and `S₀..S₃`, worst deviation 0.9 standard
  errors.
- `error_against_time_on_the_two_dimensional_expander` (ignored) — §13.3's table,
  the ledger lines, and the convergence check on the reference.
- `the_target_table` (ignored) — §13.4, with both targets asserted as measured and
  the structural fact behind the miss asserted too, so a change that moves the
  finding fails the test rather than quietly reprinting it.
- `fold_efficiency_sweep` (ignored) — §13.6.

Nothing in `src/` changed: F3 is a fixture and a measurement, and the trace, the
grating types, the eyebox and the scene were enough as they stand.

The crate is 142 tests (52 unit, 90 integration), 13 of them ignored, and
`cargo test -p taffeta-waveguide` passes: 129 run, 129 pass. `cargo clippy -p
taffeta-waveguide --all-targets` and `cargo doc -p taffeta-waveguide` are clean,
and so are `taffeta-core`, `taffeta-coatings`, `taffeta-materials`, `taffeta-io`
and `taffeta`. The Phase F throughput checks do not move (nothing in `src/`
did): `fresnel_slab` 3.81 M rays/s, the expansion fixture 3.06 M rays/s under the
default scan, the 40-mirror cascade 714 k rays/s under the BVH, and the ledger
digests of `tests/ledger.rs` still match.

`cargo test --workspace` and `cargo clippy --workspace --all-targets` are **blocked
by another worker's in-flight edit**, not by this one: `crates/taffeta-seq` is
mid-edit (it currently fails to parse), and
`crates/taffeta-seq/tests/polarized_stages.rs` calls `taffeta-core` helpers that
are not in the tree yet (`p_out_of_unit`, `sp_basis_of_unit`,
`BranchAmplitudes::prt_diagonal_with`, `BranchAmplitudes::apply_with`,
`BeamFrame::carry_with_basis`). `cargo doc --workspace` has one warning, in
`crates/taffeta-py` (an unresolved `PathStep` link).

### 13.9 What is left

- **The polarized fidelity note.** On this fixture at the converged cutoff, the
  Stokes map's `S₀` differs from the energy map by 1.4e-4 of it (exactly 0 at the
  default cutoff), i.e. one deep path's field power and its branch weight disagree
  in the last digits. That is the polarized half of the tracer, which F1 owns, so
  it is reported and not touched; the test that would catch it is pinned to 1e-3
  of the map with the measurement named beside it.
- **A fixture the cutoff cannot saturate.** The honest next fixture for roulette is
  one whose tree keeps growing past `1e-8` — more bounces on a thinner plate, or
  several fold regions handing momentum back and forth. That is the regime where a
  drawn estimate is the only affordable estimate, and this report gives the
  criterion (§13.7) to recognise it.
- **The look-ahead is still one surface deep**, as §11.9 left it. Nothing in this
  fixture wanted two: the deliveries it follows are the out-coupler's own orders.

## 14. Phase F review: a diffraction order's field was not transverse, 2026-12-11

The Phase F Python worker reported that on the expansion plate the two orthogonal
input states delivered 0.300 and 0.760 of a ray's energy. The scalar trace delivers
0.760. The plate has only gratings, which have no polarization model, and bare faces
met by total internal reflection, where `|r_s| = |r_p| = 1`. So nothing on the plate
can tell s from p apart in power, and both states must deliver the scalar ledger.

**The cause.** A branch's operator was always written in the hit's own `(ŝ, p̂_in)`
pair, with `ŝ = k̂_in × n̂`. That is right for reflection and refraction, which stay
in the plane of incidence. A diffraction order can leave that plane:

- at normal incidence, `ŝ` is only the fallback axis (`+x`), and the expansion
  plate's in-coupler diffracts along x;
- on any grating whose vector is out of the plane of incidence (conical
  diffraction), such as a fold grating, or a skew ray on a sequential `DGRATING`.

Then `ŝ` is not transverse to the outgoing ray, the child's field gets a component
along its own direction, and the next hit's projection drops it. The trace booked
that lost power as `absorbed`: 60 % of one state on the expansion plate, and 1.4e-4
of the map on the F3 expander (§13.9's "polarized fidelity note").

**The fix.** `taffeta_core::polarization::turning_pair` writes a branch that leaves
the plane (`|ŝ · k̂_out| > 1e-9`) in the plane the light actually turns in,
`ŝ = k̂_in × k̂_out`. The amplitudes are a grating's, equal on both channels, so the
operator is the efficiency times the rotation from `k̂_in` to `k̂_out`. Every
in-plane branch keeps the hit's pair bit for bit. Both the waveguide's polarized
tracer and `taffeta-seq`'s polarized trace use it.

**What moved:**

- The polarized expansion ledger digest in `tests/ledger.rs` (all five words). The
  interaction count is unchanged at 776.
- The plain polarized draw digest in `tests/polarized.rs`. For the s state, all
  words moved. For the p state, the ledger and field words are bit-identical, and
  only the operator and frame words moved.
- The waveguide polarized bench now sums to Σ 151.980, the scalar sum, where it
  was 60.04.
- Every scalar digest is unchanged.

**New tests:**

- `both_states_deliver_the_scalar_ledger_on_the_expansion_plate` (ledger.rs): every
  ray, both states, every bucket, to 1e-12.
- `a_skew_ray_on_a_grating_keeps_its_power_in_both_polarization_states`
  (taffeta-seq `tests/diffractive.rs`). It fails without the fix: 0.647 against
  0.700.
- `a_turning_pair_is_transverse_to_both_rays` (taffeta-core).
- The F3 expander's `S₀`-against-energy check, tightened from 1e-3 to 1e-12 of the
  map.

## 15. Phase G (G1): the shared polarization invariants, 2026-12-11

The three invariants of §14's last paragraph are now a checked property of every
polarized fixture, not a thing the tests happen to imply. The checker is
`taffeta_core::polarization::invariants` (`#[doc(hidden)]`, test support): (a) the
field is transverse to the ray after every branch, (b) a deposit's `S₀` is the
energy booked for it, (c) on a scene with no s/p *power* model both orthogonal
states book the scalar ledger, each bucket per ray, to 1e-12 relative.
`crates/taffeta-waveguide/tests/polarization_invariants.rs` sweeps it over the
expansion plate, the F3 expander, the light pipe (n = 1.5 and 1.8, both launch
angles), the coated pipes and their unfolded twins, and an eyebox-aware polarized
draw — both states everywhere. Every one passes.

**One change to this crate.** `PathStep` gained `direction`, the unit direction the
branch left the surface in: a path record says where the light was and how much it
carried, and without the direction it cannot say where that light was going, which
is exactly what invariant (a) has to compare the field against. It is written at
the three `PathStep` sites in `trace.rs` (the scalar loop writes the child's
direction too, so a record is uniform), it costs 24 bytes per recorded step, and
recording is off by default — the tracer's hot loops are untouched, and the
pinned digests of `tests/ledger.rs` and `tests/polarized.rs` were re-run unchanged.

**(c) is exact only while the two states follow the same tree**, which is why the
light-pipe fixture launches above the critical angle: below it a bare face
transmits with `T_s ≠ T_p`, the two states then branch to different powers, the
cutoff prunes them differently, and the ledgers agree only to the round-off of a
30-interaction branching tree (2.6e-10 relative here, on a bucket the scalar trace
held at zero). The invariant is a statement about *power*, and a Fresnel
transmission is not power-neutral between the channels.

**Negative control.** With `turning_pair` neutered back to the hit's own pair, the
expansion plate's and the F3 expander's sweeps fail with an (a) residual of
**7.778e-1** on every in-coupler step. That is the §14 defect, now caught by an
invariant rather than by a number someone had to notice.

Nothing else here moved: this wave made no change to the tracer's arithmetic, and
the waveguide polarized/scalar ratio is G2's.

The sequential half is `crates/taffeta-seq/MILESTONE.md` §13.

## 16. Phase G (G2): roulette where the cutoff cannot save the tree, 2026-12-11

§13 left one question open. Its target failed for a reason that was arithmetic
rather than optical: at a `1e-4` cutoff a followed branch carries at least `1e-4`
of the input, so the deterministic tree has at most `1e4` interactions per ray,
and on that plate the geometry ended it at `8.1e3` before the cutoff did. The
workstream asked for the fixture where that reasoning stops: a thinner plate, fold
regions that hand momentum back, weak per-hit efficiencies. This is that fixture,
and the answer it gives.

**The short answer, stated up front because it is the finding.** The fixture does
what it was built to do: its deterministic tree is 1 795 → 7 295 → 117 455 →
1 992 417 → 3 219 974 interactions per ray at cutoffs `1e-4`, `1e-6`, `1e-8`,
`1e-9`, `1e-10`, i.e. it multiplies 17-fold per decade down to `1e-9` and is then
closed by the **rim**, not by the cutoff — the deepest path of any branch is 314
interactions at every cutoff from `1e-6` down, and 315 at `1e-10`. On it the
eyebox-aware draw reaches 1 % RMS in 52.3 ms against the deterministic trace's
73.7 ms: the draw is **1.4× cheaper**, and the 10× target is **missed by 7×**.
Charged against the `0.1 %`-converged row the F3 table form would print (`2e-9`,
204 ms) the draw is 3.9× cheaper and the target is missed by 2.6×; the two readings
differ only in which deterministic error the comparison pays for, so §16.4 reports
both. The sweep of §16.5 says why and where the regime is: the ratio of the two
schemes runs 4.89 → 10.05 → 0.70 → 1.35 → 1.69 across plates from 40 to 120 mm,
so parity sits near 70–80 mm and the drawn estimate never gets ten times ahead —
its own per-batch error climbs from 3.8 % to 31.0 % over the same sweep, because a
diffractive plate deepens the deterministic tree and lengthens the drawn chain in
the same motion.
§16.6 is the criterion with numbers.

Measured on the working tree at `d0c490d` plus `tests/roulette_loop.rs`. Release,
32 logical cores, `--test-threads=1`, three complete runs of `cargo test --release
-p taffeta-waveguide --test roulette_loop -- --ignored --nocapture`, medians with
ranges on every wall-clock column. The machine was shared with the other Phase G
workers; the three runs agree within 3 % on every row, so none was discarded.

### 16.1 The fixture: a thin plate whose fold orders come back

`tests/roulette_loop.rs`. A 0.4 mm, n = 1.8 plate 80 mm long and 24 mm tall,
λ = 532 nm, on an absorbing rim:

| part | what it is |
|---|---|
| in-coupler | 380 nm period along x, order +1 at efficiency 1.0, so the guided in-plane momentum is `n sin θ = λ/Λ = 1.4` (θ = 51.06° inside the plate) and the beam meets a face every `2 t tan θ = 0.99 mm` — 2.5× the bounce rate of §13's 1 mm plate |
| fold grating | the top face from x = −37 to −12 mm, vector along y, period 665 nm (`λ/Λ = 0.8`), orders **±1 at 0.40 % each**, order 0 at 99.2 %. Their momentum, `√(1.4² + 0.8²) = 1.612`, fits the plate's 1.8 and not the air's 1.0, so each order is a guided turn: it walks away in y at 0.4 mm a bounce, comes back on the next fold hit, and every fold hit splits the beam three ways |
| out-coupler | the top face from x = −11 to 39 mm, the same 380 nm period along x, order −1 graded linearly from 0.30 % to 2.5 % for the delivery, and order −2 at **0.30 %** for the guided ghost. Its momentum is `1.4 − 2·1.4 = −1.4`: the beam's own reversed, so a ghost goes back along the ladder and re-enters the fold region. That is the order that *returns* |
| rim | absorbing, so the guided leftover is `edge` |
| eye | a detector 5 mm above the top face over the out-coupler footprint, `8 × 1` bins across it |
| input | 25 rays, one 5 × 5 bundle over 0.4 × 0.2 mm, launched **inside** the plate at the design angle, 0.04 of the flux each |
| limits | cutoff `1e-4`, `max_depth` 1 048 576, safety cap 3e7 interactions per ray (never reached) |

The efficiencies are the weak end of what a diffractive waveguide uses: a fold that
turns 0.8 % of the guided power per hit into its two in-plane orders, an out-coupler
graded from 0.3 % to 2.5 %, and a 0.3 % second-order ghost — the sort of profile a
real out-coupler is graded *through*, and a ghost level real gratings produce.

**Why the input is launched inside the plate.** The obvious alternative — an
in-coupler grating at unit efficiency — also couples a *returning* beam out, and on
this plate that is not a small effect: with a 0.5 × 3 mm in-coupler at `η = 1` in
place of the launch, 27 % of the input left through that footprint and the delivered
energy fell from 0.386 to 0.245. The fixture is about the guided loop, so it starts
at the loop, with the ideal in-coupler's output and not its own loss.

### 16.2 Branches per ray against the cutoff

One ray, deterministic, medians of the three runs; the interaction count is fixed by
the geometry and repeats exactly, the time is the wall clock of that one ray:

| cutoff | interactions per ray | time (ms) | deepest branch | booked as cutoff |
|---|---|---|---|---|
| 1e-4 | **1 795** | 0.7 | 159 | 2.0e-3 |
| 1e-6 | **7 295** | 2.6 | 314 | 2.6e-4 |
| 1e-8 | **117 455** | 40.3 | 314 | 2.6e-5 |
| 1e-9 | **1 992 417** | 660 | 314 | 4.3e-6 |
| 1e-10 | **3 219 974** | 1 054 | 315 | 4.4e-6 |

Read against §13.2's table, which is the point of the fixture:

| cutoff | F3 expander (§13) | this plate |
|---|---|---|
| 1e-4 | 1 425 | 1 795 |
| 1e-6 | 3 558 | 7 295 |
| 1e-8 | 8 114 (saturated) | 117 455 |
| 1e-10 | — | 3 219 974 |

F3 saturates between `1e-6` and `1e-8` because the rim ends its branches; this plate
multiplies 17-fold per decade for two further decades. What finally closes it is
geometry, not the cutoff: the deepest branch is 314 interactions at `1e-8` and 315 at
`1e-10`, i.e. a path dies at the rim after about 314 face hits (a 155 mm walk in a
0.4 mm plate), and the tree can only widen by branching within that depth. At `1e-10`
it holds 3.2e6 branches of weight ≥ `1e-10` — a millionth of the `1/cutoff = 1e10` the
cutoff would allow, and 400× what the F3 plate could reach. Those extra branches
deposit nothing that can be seen: traced over the bench's 25 rays, the `1e-10` map is
bin-identical to the `1e-9` reference's (rms exactly 0) and its delivered total is the
same to six decimals (`0.386413`), while the edge rises from `0.608156` to `0.608552`.
The `4.0e-4` the finer cutoff adds all lands on the rim.

### 16.3 Error against time

The reference is the deterministic map at `1e-9`, and it is converged: at `1e-8` the
same run's map is **0.698 %** RMS away from it, identical in every bin that holds 1 %
of the energy, and at `1e-10` — ten times finer, 1.6× the branches — the map is
bin-identical to it outright: below `1e-9` only the tree grows, and what it grows onto
the rim (§16.2). Its ledger is `delivered 0.3864 | edge
0.6082 | escaped 0.0048 | cutoff 5.94e-4`: 61 % of the light leaves
through the blackened rim, which is where the fold's ±y beams end. Rows are `batches ×
25` rays of one plate, so a row's error is the error of an estimate over its rays and
its time is what that estimate cost, best of that row's passes.

| scheme | batches | rays | time (ms) | hits/ray | worst bin | rms | nine-point | bias (se) |
|---|---|---|---|---|---|---|---|---|
| deterministic 1e-4 | 1 | 25 | 1.23 (1.21–1.28) | 1 746 | 4.97 % | 1.433 % | 0.533598 | — |
| deterministic 1e-5 | 1 | 25 | 4.63 (4.61–4.74) | 7 314 | 2.96 % | 1.020 % | 0.533598 | — |
| deterministic 1e-6 | 1 | 25 | 4.73 (4.69–4.82) | 7 314 | 2.96 % | 1.020 % | 0.533598 | — |
| deterministic 1e-7 | 1 | 25 | 74.58 (73.84–75.52) | 115 291 | 0.74 % | 0.698 % | 0.534342 | — |
| deterministic 1e-8 | 1 | 25 | 74.58 (74.32–75.65) | 115 291 | 0.74 % | 0.698 % | 0.534342 | — |
| plain draw | 1 | 25 | 0.16 | 124 | 159.55 % | 99.792 % | 0.250000 | — |
| plain draw | 16 | 400 | 2.28 (2.21–2.32) | 119 | 46.91 % | 20.655 % | 0.269231 | 2.5 |
| plain draw | 64 | 1 600 | 8.37 (8.10–8.54) | 129 | 14.67 % | 7.997 % | 0.450000 | 1.3 |
| eyebox-aware | 1 | 25 | 0.31 (0.30–0.32) | 185 | 17.48 % | 12.288 % | 0.487148 | — |
| eyebox-aware | 16 | 400 | 4.72 (4.66–4.90) | 172 | 2.91 % | 1.245 % | 0.518138 | 1.5 |
| eyebox-aware | 64 | 1 600 | 18.26 (17.96–18.55) | 189 | 1.40 % | 1.024 % | 0.529800 | 1.0 |
| eyebox-aware | 256 | 6 400 | 72.37 (70.78–74.96) | 189 | 1.07 % | 0.811 % | 0.532639 | 1.3 |

The nine-point ratio shows what the rms does not: one plain batch leaves five of the
eight bins empty (0.250), where the eyebox-aware draw lands on 0.487 at one batch and
converges to the reference's 0.532639. Both draws are unbiased — the worst bias in the
table is 2.5 standard errors — and the eyebox-aware one is the better estimate at
every ray count: 12.29 % against 99.79 % from one batch, 0.81 % against 7.997 % from
the same 6 400 rays.

The ledger per scheme at the default cutoff, so the map's budget is on the page beside
its error:

```text
ledger deterministic : delivered 0.382605 | edge 0.510426 | escaped 0.000000 | cutoff 1.070e-1 | 1746 interactions per ray | 50.6 deliveries per ray
ledger plain draw    : delivered 0.560000 | edge 0.440000 | escaped 0.000000 | cutoff 0.000e0  |  124.12 interactions per ray |  0.6 deliveries per ray
ledger eyebox-aware  : delivered 0.431004 | edge 0.563270 | escaped 0.005725 | cutoff 0.000e0  |  184.72 interactions per ray | 43.0 deliveries per ray
```

The F3 table form puts its deterministic row at "a cutoff that converges the map to
0.1 %". On this plate that is not `1e-7` but two decades finer, and the target's factor
depends on which row is meant, so the cutoff is named here rather than assumed:

| cutoff | interactions per ray | time (ms) | rms against the converged map |
|---|---|---|---|
| `1e-8` | 115 291 | 72.2 (72.0–73.9) | 0.698 % |
| `7e-9` | 115 291 | 72.1 (72.1–72.7) | 0.698 % |
| `5e-9` | 128 957 | 80.6 (80.6–82.2) | 0.329 % |
| `3e-9` | 133 805 | 84.9 (83.6–85.2) | 0.149 % |
| `2e-9` | 310 610 | 203.9 (199.6–205.5) | **0.029 %** |
| `1.5e-9` | 494 490 | 313.4 (309.6–316.3) | 0.0000 % |
| `1e-9` | 1 962 545 | 1 186 (1 173–1 198) | 0.0000 % |

The error is not a smooth function of the cutoff: `1e-8` and `7e-9` trace the very same
tree, and the map falls from 0.149 % to 0.029 % between `3e-9` and `2e-9` because one
family of branches carrying two thirds of the remaining error is ruled out there. The
coarsest cutoff inside 0.1 % is `2e-9` at 204 ms — the row the F3 form would print, and
2.8× the row §16.4 measures the target against.

### 16.4 The target

The rule the workstream set — "choose the deterministic cutoff that just reaches
1 %" — is read off §16.3: `1e-6` is 1.020 % and is out, `1e-7` is 0.698 % and is the
coarsest that reaches it. Its tree is 115 291 interactions per ray, so it is traced in
one pass and costs what that pass costs.

| row | one batch (ms) | hits/ray | deliveries/ray | one-batch rms | batches for 1 % rms | time for 1 % rms (ms) |
|---|---|---|---|---|---|---|
| deterministic 1e-7 | 73.7 | 115 291 | — | exact at its cutoff (0.698 % from converged) | — | **73.7** |
| deterministic 2e-9 (the F3 form's 0.1 % row) | 203.9 | 310 610 | — | exact at its cutoff (0.029 % from converged) | — | **203.9** |
| plain draw | 0.14 | 124 | 0.6 | 142.47 % | 20 297 | 2 892 |
| eyebox-aware | 0.31 | 189 | 42.0 | 12.98 % | 168 | **52.3** |

Two deterministic rows, so two readings of the target, and one verdict: against the 1 %
row the draw takes 0.71 of the deterministic time (missed by 7×), against the
0.1 %-converged row 0.26 (missed by 2.6×). The 2.8× between the two rows is the whole of
the difference, which is why §16.6 writes the criterion in terms of the deterministic
trace's own error rather than in terms of a cutoff's name.

| Target | Goal | Result | Status |
|---|---|---|---|
| Deterministic trace vs the eyebox-aware draw, at 1 % RMS | the draw ≤ 1/10 of the deterministic trace's time | 52.3 ms against 73.7 ms at equal 1 % error: the draw takes **0.71** of the deterministic time (0.70–0.71 across runs), 1.4× cheaper; against the 0.1 %-converged `2e-9` row, 52.3 against 203.9 ms, **0.26**, 3.9× cheaper | **missed**, by 7× at equal error and by 2.6× against the 0.1 % row |
| Eyebox-aware draw vs the plain draw, at equal error | the draw smaller by a factor | 52.3 ms against 2 892 ms: **55×** | met |
| The tree keeps multiplying past 1e-8 | `1e-4` → `1e-8` grows | 1 795 → 117 455 → 1 992 417 → 3 219 974 (`1e-4`, `1e-8`, `1e-9`, `1e-10`), closed by the rim at a depth of 315 | met |
| Unbiasedness, scalar | the mean matches the converged map | 256 seeds × 3 rays on a reduced plate: worst bin 1.9 standard errors | met |
| Unbiasedness, polarized (Stokes) | the same, `S₀..S₃` | within 1.4 standard errors, and `S₀` is the energy map to 1e-12 | met |

The look-ahead is worth 55× against the plain draw, 1.4× against the exact trace at
equal error and 3.9× against the 0.1 %-converged one. All three are the same
statement about this plate: a drawn ray follows one path (185 interactions) and
takes its 42 deliveries out of it, and the map a path of that length can build from
25 rays is a 13 % estimate.

### 16.5 The sweep: one point of a family, and where the crossover is

The same stipple on five plate sizes, 40 to 120 mm (the height is always 0.3 of the
width). Three runs, medians; the structural columns — hits, errors, batch counts —
are fixed by the configuration and repeat exactly.

| plate | cutoff for 1 % | det hits/ray | det ms | aware one-batch rms | aware batches for 1 % | aware 1 % ms | draw/det |
|---|---|---|---|---|---|---|---|
| 40 mm | `1e-4` | 694 | 0.5 | 3.81 % | 15 | 2.4 | **4.89** (4.62–5.29) |
| 60 mm | `1e-4` | 1 086 | 0.8 | 5.70 % | 32 | 7.9 | **10.05** (9.71–10.30) |
| 80 mm | `1e-7` | 115 291 | 74.4 (73.4–74.6) | 12.98 % | 168 | 53.5 (51.4–53.8) | **0.70** (0.70–0.72) |
| 100 mm | `< 1e-8` | 223 639 | 143.7 (143.3–143.8) | 22.25 % | 495 | 194.7 (191.2–200.8) | **1.35** (1.33–1.40), a bound |
| 120 mm | `< 1e-8` | 381 891 | 244.6 (244.6–245.1) | 31.00 % | 961 | 414.3 (404.8–427.3) | **1.69** (1.65–1.75), a bound |

The two rows below `1e-8` are bounds in one direction. Their maps do not reach 1 % at
the finest cutoff the bench affords (`1e-8`: 1.12 % and 1.59 % from the `1e-9`
reference), and the deterministic tree only grows below it, so the deterministic trace
will cost *more* there than the row's time and the ratio is an upper bound on the
draw's advantage. Two further numbers are on the page for the record: the plates
deliver 0.257 / 0.332 / 0.386 / 0.416 / 0.442 of the input and the rest goes to the
rim, which is why the family's tree is closed by geometry and not by the cutoff.

The ratio has a single minimum and it is 0.70, at 80 mm: a plate small enough that the
map's own 1 % is reached at `1e-7`, and large enough that the map is not yet converged
at `1e-4`. On either side the deterministic trace wins back the difference — at 40 and
60 mm because its own map is essentially exact at `1e-4` (0.16 % and 0.41 %) and costs
0.5–0.8 ms, at 100 and 120 mm because the drawn estimate's error grows faster than the
deterministic tree's cost.

Every ratio in the table is against the 1 % row. Moving the 80 mm plate to the
`0.1 %`-converged row divides its ratio by 2.8 and puts the draw ahead there (0.26);
the 40 and 60 mm plates are already exact at `1e-4` and do not move. The family's rule
is therefore unchanged, and it is stated by the deterministic map's own error, not
by a cutoff: the draw wins where the deterministic map needs a fine cutoff to
converge, which is every plate past about 70 mm — and never by ten, because the
drawn chain deepens with the tree.

### 16.6 The criterion, with numbers

Two costs, both measured on every row of §16.3 and §16.5:

- The deterministic trace's 1 % costs `τ·N(c*)`, where `N(c*)` is the tree at the
  coarsest cutoff that reaches 1 % and `τ = 0.64 µs` per interaction per ray (1.21 ms
  / 1 746, 4.63 / 7 314, 73.84 / 115 291, 143.7 / 223 639 — the same `τ` on every row).
- The drawn estimate's 1 % costs `(e₁/0.01)²·t_batch`, where `e₁` is the error of one
  batch of 25 rays and `t_batch` is the 0.29–0.44 ms a batch costs with the look-ahead
  on. `e₁` is not a free parameter: a map built from `D` deposits in `B` bins has a
  per-bin error of order `√(B/D)`, and the measured `e₁` follows it — `D = 42`, `B = 8`,
  `√(8/42) = 44 %`, against 13 % measured, because the energy-weighted rms counts the
  heavy bins and the deposits are spread over them.

A 10× win therefore needs

```text
N(c*)  >=  10 · (e₁/0.01)² · t_batch / τ
```

At the 80 mm plate (`e₁ = 12.98 %`, `t_batch = 0.30 ms`) that is `N(c*) >= 7.9e5`, and
the plate offers 1.15e5: the predicted 74 ms against 51 ms is what §16.4 measured
(73.7 against 52.3). Read against the 0.1 %-converged row instead, `τ·N(c*)` is
204 ms and the criterion wants `N(c*) >= 7.9e5` where the plate still offers 3.1e5, so
the same inequality misses by 2.6× rather than 7×: the criterion is one inequality with
the deterministic row's own error in it, and the two readings differ by that error and
nothing else. At 100 mm (`e₁ = 22.25 %`, `t_batch = 0.39 ms`) the demand is
`3.0e6`, while the plate's tree at `1e-8` is 2.2e5 and its own 1 % lies below that. So
the criterion is not the cutoff's name, the tree's size or the deposit count alone: it
is that the drawn error has to stay where a 40 mm plate puts it.

**Why it does not.** Across the sweep `e₁` climbs 3.81 → 5.70 → 12.98 → 22.25 → 31.00 %
(a factor of 8) and `t_batch` 0.16 → 0.24 → 0.30 → 0.39 → 0.44 ms, so the drawn
estimate's 1 % climbs 2.4 → 7.9 → 52 → 195 → 414 ms, a factor of 170, while the
deterministic trace's 1 % climbs 0.5 → 0.8 → 74 → 144 → 245 ms, a factor of 490. The
two cross once, near 70–80 mm, and past it the deterministic cost no longer grows
faster than the draw's. The mechanism is in the drawn path: 185 hits and 42 deliveries
per ray at 80 mm, 306 hits and 65 deliveries at 120 mm. The tree outgrows the path
(1.15e5/185 = 620× at 80 mm, 1.25e3× at 120 mm), but a roulette ray renormalizes at
every undetermined hit, so its deposits are one correlated chain of weights rather than
65 independent samples: a longer chain is a heavier-tailed estimate, and the extra
deposits buy less than they cost. That is also why §13's target was reachable from the
other direction — the plain draw's deposits are so few (0.6 per ray) that the
look-ahead wins 55× on them, while the *deterministic* trace prunes the same branches
for free.

What a 10× fixture would have to look like, in one sentence: a plate where the drawn ray
stays at ~150 interactions with ~40 deliveries *while* the deterministic map needs a
million interactions per ray to reach 1 % — i.e. a scene whose deep branches deliver
without lengthening the undetermined chain, which no plate of this family is.

### 16.7 What the fixture found about the rims

While looking for a variant whose map converges more slowly, the plate was also run with
`EdgeWalls::polished()`, where the guided beam is confined by total internal reflection
at the rim instead of being absorbed. The measurement does not match that intent, and it
is recorded here because it is reproducible and because the rim is this crate's own
construction:

- A direct probe of all four rims with the plate's own guided states (`p = (1.4, 0)`,
  `(1.4, ±0.8)`, `(1.4, ±1.6)`) returns a single `TotalInternalReflection` branch at
  every one of them, with `front_face` true and `n₁ = 1.8`, `n₂ = 1.0`.
- The full trace of the same plate with those rims loses **47.8 %** of the input as
  `escaped`, and making either the `−y` or the `+y` rim absorbing instead captures
  exactly half of it (`edge` 0.2389 and `escaped` 0.2389). With an absorbing rim the
  same trace escapes nothing at all (`edge` 0.9776, `escaped` 0.0000).
- So the loss is at the two rims a direct probe says reflect, and the mechanism was
  **not established** in this pass. The bench above uses the absorbing rim, which books
  that light as `edge` with no escapes, and no number in §16.2–§16.6 depends on the
  polished path.

### 16.8 Tests added (6, three of them ignored)

`tests/roulette_loop.rs`:

- `the_plate_is_a_returning_fold` — the grating arithmetic from the geometry alone
  (guided 51.06°, a face hit every 0.9899 mm, the fold's 1.612 inside the plate's 1.8
  and outside the air's 1.0, the ghost's −1.4 guided), then the trace: 26 fold hits on
  the first pass, the tree at `1e-4`, `1e-5`, `1e-6`, `1e-8` non-decreasing and 30× its
  `1e-4` self by `1e-8`, above 1e5, and 100× the drawn path's 189.
- `the_scalar_roulette_mean_is_the_converged_map` — 256 seeds × 3 rays on a 24 mm
  plate, both draws within four standard errors on every bin, and the eyebox-aware mean
  closer than the plain draw's on the same rays.
- `the_polarized_roulette_mean_is_the_converged_map_in_the_stokes_parameters` — the
  same, for the delivered energy and `S₀..S₃`; `S₀` is the energy map to 1e-12 of it,
  because the plate's gratings have no s/p power model.
- `error_against_time_on_the_returning_fold` (ignored) — §16.2, §16.3 and the ledger
  lines: the `1e-10` convergence check that shows the reference's map is already closed
  at `1e-9`, and the cutoff table that names the `0.1 %`-converged row (`2e-9`, 204 ms)
  the F3 table form asks for.
- `the_target_table` (ignored) — §16.4, with the finding itself asserted: the look-ahead
  must be no more expensive than the exact trace at equal error, so a change that takes
  the draw back above it fails the test instead of quietly reprinting it.
- `the_crossover_sweep` (ignored) — §16.5, one row per plate size.

Nothing in `src/` changed: G2 is a fixture and a measurement, and the tracer, the
grating types, the eyebox and the scene were enough as they stand.

The crate is 155 tests (52 unit, 103 integration), 15 of them ignored, and
`cargo test -p taffeta-waveguide --release` gives 140 run, 140 pass, 0 fail.
`cargo clippy -p taffeta-waveguide --all-targets` and `cargo doc -p taffeta-waveguide`
are clean, and the Phase F throughput checks do not move (nothing in `src/` did).

`cargo test --workspace` (830 passed, 0 failed, 30 ignored in release),
`cargo clippy --workspace --all-targets` (0 warnings) and `cargo doc --workspace --no-deps`
(0 warnings) are clean with G1's and G3's in-flight edits in the tree at the time of
writing.

The polarized half of the tracer is G1's; §15 has that side.
