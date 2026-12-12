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

## 17. Phase H (H2): the facet-array waveguide, 2026-12-11

§13 and §16 measured a diffractive plate and a returning fold, and both left the
same question: where a *real* reflective waveguide's tree explodes. The owner
answered it — real designs carry 20 or more embedded partially reflecting facets,
the guided beam crosses every facet several times from both sides, and every
crossing splits it. This section is that fixture, its physics, its tree, its
bench, and the estimator change the bench needed.

**The short answer, stated up front because it is the finding.** The facet array
does what it was built to do — at 40 facets the deterministic tree is 794 → 6 660
→ 102 681 → 924 471 interactions per ray at cutoffs `1e-4`, `1e-6`, `1e-8`,
`1e-10`: 12.7× the F3 plate's saturated 8 114 at `1e-8`, and within a factor of
3.5 of the G2 plate's 3.2e6 at a quarter of its cutoff. On it the eyebox-aware draw
reaches 1 % RMS in **5.2 ms against the deterministic trace's 14.7 ms: the draw
is 2.8× cheaper**, and the 10× target is **missed by 3.6×**. The crossover in `N`
is **30**: below it the deterministic trace wins (at 20 facets by 50×), at 30 the
two are level (1.00) and at 40 the draw leads. §17.6 puts that against §16.6's
criterion, which is now the sharpest statement in this report: the fixture offers
**1.9e4** interactions per ray at the 1 % cutoff where the criterion wants
**4.8e4**, so 2.8× is what the numbers predict and not a disappointment of the
estimator. The 2-D array multiplies far harder (5.6e6 at `1e-10`) but its *map*
converges slowly, so it is the worst of the five for the draw (0.25): a drawn ray
delivers 642 times and renormalizes at every undetermined hit, and 642 correlated
deposits are worth less than their number.

**§17.9 adds the option the owner asked for during this wave, and it revises the
number above rather than confirming it.** A loop that stops when the *batch
spread* says its error is at or below 1 % — with no reference map in sight —
finds the plate's per-batch error to be **7.7 %**, not the 3.94 % that §17.4's
5.2 ms rescaling assumed, so the 1 % request needs **56 batches and 26.1 ms**
against the deterministic trace's 14.8 ms at `1e-7`. At a measured 1 % target,
the deterministic trace is **1.8× cheaper** on this fixture, and the 2.8×
headline above is what an optimistic extrapolation of one row measured, not what
the sampler delivers. Nothing about the fixture or the estimator is wrong: the
spread agrees with the measurement to 4–5 % at 8 and 16 batches, and the plate's
tree is exactly as large as §17.2 says.

Measured on the working tree at `e63f13f` plus `plate.rs`'s `FacetArrayBuilder`,
the roulette half of `trace.rs`, `tests/facet_array.rs` and this section. Release,
32 logical cores, `--test-threads=1`, three complete runs of
`cargo test --release -p taffeta-waveguide --test facet_array -- --ignored
--nocapture`, medians with ranges on the wall-clock columns. The machine was
shared with H1 and H3; the three runs agree within 10 % on every row but
§17.9's 0.5 % request, which took 240 ms in one run and 99–107 ms in the other
two, and one H1 edit blocked the build for about three minutes mid-session
(§17.10).

### 17.1 The fixture and the design, as numbers

`FacetArrayBuilder` (`plate.rs`). A 1.5 mm, n = 1.75 plate 64 mm long and 16 mm
tall, λ = 532 nm, on an absorbing rim:

| part | what it is |
|---|---|
| plate | 1.5 mm of high-index glass, n = 1.75 at 532 nm; guided by total internal reflection, critical angle 34.85° |
| guidance | `n sin θ = 1.40` → θ = 53.13° from the plate normal, so the beam meets a face every `2 t tan θ = 4.00 mm` |
| in-coupling | a prism of n = 1.70 cemented on the −x end face; its beam arrives 61.04° from that face's normal and refracts to the guided angle. The face loses 0.1 % (Fresnel, `R_s` 0.18 %, `R_p` 0.017 %), which is why the prism is nearly index-matched |
| facets | **40** parallel planes tilted **26.57° from the plate normal** — exactly θ/2, the tilt that out-couples to the plate normal, and inside the 25–30° band the workstream named — pitched 1.2 mm along x from x = −24 to +22.8 mm, each spanning the plate's thickness with a 0.05 mm overshoot past both faces (`FACET_EDGE_MARGIN_MM`) and 16 mm across |
| facet reflection | `Reflective { branching: true }` with a coating each: the reflected branch is a delivery, the transmitted branch keeps going |
| stacks | **one SiO₂ film** (n = 1.46, non-dispersive) between plate glass, listed from the side the guided beam meets first, **20 nm** at the −x end of the array **to 50 nm** at the +x end, one stack per facet, 20 of them designed and 20 interpolated between them |
| out-coupling band | the up-pass meets a facet at **63.43°** from its normal — 53° from the plate plane — which is *past* the glass/SiO₂ critical angle of **56.54°**, so the film is a barrier there and its reflectance rises monotonically with thickness: **1.85 % → 10.84 %** (s 1.95 → 11.36 %, p 1.76 → 10.32 %) |
| ghost band | the down-pass meets the *same* facet at **10.30°**, far below critical, and the film is nearly transparent there: **0.36 % → 1.82 %** |
| eye | a detector 8 mm above the top face over the array, `8 × 1` bins |
| input | a 5 × 5 bundle on the coupling face, 0.04 of the flux each, launched inside the prism |
| limits | cutoff `1e-4`, `max_depth` 1 048 576 |

The angle selectivity is the whole design, and it is one film's business: a facet
is met at two angles 53° apart, and the low-index film is a Fabry–Perot barrier
above the critical angle and a weak reflector below it. The grading matters too:
a *linear* film thickness is a *quadratic* reflectance ramp (R ∝ d² at this
thickness), which is what a depleting beam wants. The film is lossless
(`R + T = 1` to 1e-16) and its s–p split is small — 2.5 % of R at the near end,
10 % at the far end — so the array is not polarization-selective beyond that.

### 17.2 Branches per ray against the cutoff

One ray — the first of the bundle, within 2 % of the 25-ray mean — deterministic,
from `the_tree_size_table`. The interaction count is fixed by the geometry and
repeats exactly:

| layout | facets | `1e-4` | `1e-6` | `1e-8` | `1e-10` | deepest at `1e-10` |
|---|---|---|---|---|---|---|
| 1-D | 10 | 107 | 665 | 1 995 | 9 703 | 81 |
| 1-D | 20 | 264 | 2 473 | 15 233 | 117 420 | 128 |
| 1-D | 30 | 507 | 4 862 | 51 300 | 436 188 | 184 |
| 1-D | 40 | **794** | **6 660** | **102 681** | **924 471** | 238 |
| 2-D | 26 (16 + 10) | 2 109 | 28 079 | 339 799 | 5 647 679 | 90 |

Read against the two earlier fixtures:

| cutoff | F3 expander (§13) | returning fold (§16) | this array, 40 facets | 2-D array |
|---|---|---|---|---|
| `1e-4` | 1 425 | 1 795 | 794 | 2 109 |
| `1e-6` | 3 558 | 7 295 | 6 660 | 28 079 |
| `1e-8` | 8 114 (saturated) | 117 455 | 102 681 | 339 799 |
| `1e-10` | — | 3 219 974 | 924 471 | 5 647 679 |

Two things are worth naming. The array **grows 9–17× per decade** and is still
growing at `1e-10`, where the F3 plate had long saturated: more facets buy the
growth, and the 2-D layout buys it far more, because a *turn* facet's two branches
both stay guided where an out-coupling facet's reflected branch leaves the plate.
The 2-D tree at `1e-10` is 5.6e6 per ray — 1.75× the G2 plate's — and its deepest
branch is only 90 interactions, i.e. it is wide, not deep.

### 17.3 Error against time

The reference is the deterministic map at `1e-9`, and it is converged: at `1e-10`
the same run's map is **0.0093 % RMS** and 0.0150 % worst bin from it. Its ledger
is `delivered 0.505670 | edge 0.297363 | escaped 0.196500 | cutoff 4.67e-4`,
at 232 522 interactions per ray and 3 350 deliveries per ray — the array is not
just a tree, it delivers 3 350 times per ray, so the map is well determined even
at the finest cutoff.

Rows are `batches × 25` rays, so a row's error is the error of an estimate over
its rays and its time is what that estimate cost, best of that row's passes:

| scheme | batches | rays | time (ms) | hits/ray | worst bin | rms | nine-point | bias (se) |
|---|---|---|---|---|---|---|---|---|
| deterministic `1e-4` | 1 | 25 | 0.81 (0.77–0.91) | 836 | 4.34 % | 1.977 % | 0.464321 | — |
| deterministic `1e-6` | 1 | 25 | 5.86 (5.78–6.48) | 7 537 | 3.88 % | 1.568 % | 0.464180 | — |
| deterministic `1e-8` | 1 | 25 | 91.93 (88.92–95.31) | 111 879 | 0.01 % | 0.007 % | 0.459918 | — |
| plain draw | 1 | 25 | 0.13 (0.11–0.16) | 60 | 100.00 % | 39.372 % | 0.500000 | — |
| plain draw | 8 | 200 | 0.76 (0.75–1.14) | 65 | 43.84 % | 14.714 % | 0.380952 | 1.0 |
| plain draw | 32 | 800 | 2.87 (2.87–3.29) | 55 | 23.38 % | 11.715 % | 0.571429 | 1.3 |
| plain draw | 128 | 3 200 | 11.44 (11.44–13.80) | 58 | 9.49 % | 3.486 % | 0.509434 | 1.2 |
| eyebox-aware | 1 | 25 | 0.33 (0.32–0.45) | 132 | 6.21 % | 3.910 % | 0.478832 | — |
| eyebox-aware | 8 | 200 | 2.68 (2.68–3.49) | 132 | 4.89 % | 2.924 % | 0.483146 | 1.8 |
| eyebox-aware | 32 | 800 | 10.30 (10.30–11.85) | 131 | 1.15 % | 0.697 % | 0.462527 | 2.9 |
| eyebox-aware | 128 | 3 200 | 40.90 (37.61–42.83) | 131 | 0.69 % | 0.287 % | 0.460535 | 4.3 |

Both draws are unbiased — the worst bias is 4.3 standard errors over the bins
holding at least 1 % of the map, on the noisiest row — and the eyebox-aware draw
is the better estimate at every ray count: 3.91 % against 39.37 % from one batch,
0.287 % against 3.486 % from the same 3 200. The nine-point ratio says what the
rms does not: one plain batch leaves bins empty and lands on 0.500 by accident of
two bins, while the aware draw starts at 0.479 and converges to the reference's
0.4605.

The ledger per scheme at the default cutoff:

```text
ledger deterministic : delivered 0.496964 | edge 0.291155 | escaped 0.178462 | cutoff 3.342e-2 | 836.2 interactions per ray | 11.8 deliveries per ray
ledger plain draw    : delivered 0.480000 | edge 0.280000 | escaped 0.240000 | cutoff 0.000e0  |  60.3 interactions per ray |  0.5 deliveries per ray
ledger eyebox-aware  : delivered 0.499576 | edge 0.300644 | escaped 0.192044 | cutoff 7.736e-3 | 131.8 interactions per ray | 10.6 deliveries per ray
```

The plain draw delivers **half a time per ray**, which is why its one-batch map
is 39 % off: it follows one chain per hit and a chain crosses ~60 facets, each
out-coupling once. The look-ahead is what turns those crossings into deposits.

### 17.4 The target

The rule the workstream set — "choose the deterministic cutoff that just reaches
1 %" — is read off §17.3 and the ladder below it. On 40 facets the coarsest
cutoff that reaches 1 % is **`1e-7`**: `1e-6` is 1.568 % and is out, `1e-7` is
0.549 % and is in. Its tree is 19 066 interactions per ray, so it is traced in one
pass.

| row | one batch (ms) | hits/ray | deliveries/ray | one-batch rms | batches for 1 % rms | time for 1 % rms (ms) |
|---|---|---|---|---|---|---|
| deterministic `1e-7` | 14.67 | 19 464 | — | exact at its cutoff (0.549 % from converged) | — | **14.67** |
| plain draw | 0.095 | 55 | 0.7 | 66.27 % | 4 392 | 415.9 |
| eyebox-aware | 0.333 | 131 | 10.8 | 3.94 % | 16 | **5.2** |

That last cell is an *extrapolation*: it rescales one batch's error as `1/√B`.
§17.9 measures the same request with the batch spread instead and lands at 26 ms
— the plate's per-batch error is 7.7 %, not 3.94 %, so 1 % needs 56 batches. The
number below is kept as it was written, because where it goes wrong is the point
of §17.9.

| Target | Goal | Result | Status |
|---|---|---|---|
| Deterministic trace vs the eyebox-aware draw, at 1 % RMS, `N = 40` | the draw ≤ 1/10 of the deterministic trace's time | 5.2 ms against 14.7 ms: the draw takes **0.36** of the deterministic time (0.33–0.35 across runs), i.e. **2.8× faster** | **missed**, by 3.6× |
| The same, `N ≥ 20` | as above for every `N ≥ 20` | at 20 facets the deterministic trace wins by 50× (§17.5); the target is met from `N = 40` only, and there by 2.8× and not 10× | **missed** |
| Eyebox-aware draw vs the plain draw, at equal error | the draw smaller by a factor | 5.2 ms against 415.9 ms: **80×** | met |
| The tree keeps multiplying past `1e-8` | `1e-4` → `1e-8` grows | 794 → 102 681 (40 facets), 2 109 → 339 799 (2-D), still growing at `1e-10` | met |
| The pupil is roughly uniform with the graded design | state the uniformity | min/max **0.359**, nine-point **0.464**, 8 of 8 bins lit; the ungraded array (50 nm everywhere) gives **0.088** and 0.323 | met |
| Both sides, both bands | the guided beam meets each facet from both sides, at the two bands, and the test shows it | one ray's 382 recorded paths: **1 648** facet hits in the 63.4° band and **3 407** in the 10.3° band, **2 165** from the +normal side and **3 369** from the −normal side; 8 of 8 facets met in both bands | met |
| Ghosts counted, and where geometry says | ghosts weak, not zero, and located | the film ladder delivers **10.45 %** more than the same design with the ghost band switched off, and all 8 bins move; the ghost band adds 0.0477 to the reduced map | met |
| Unbiasedness, scalar | the mean matches the converged map | 256 seeds × 3 rays on a reduced array: worst bin **1.5** standard errors | met |
| Unbiasedness, polarized (Stokes) | the same, `S₀..S₃` | 256 seeds × 3 rays: within **1.2** standard errors, worst deviation 0.97 % of the exact; `S₀` is the energy map to 1e-9 | met |

The look-ahead is worth 80× against the plain draw and 2.8× against the exact
trace at equal error. Everything in that sentence is a statement about the same
thing: a drawn ray follows one chain (131 interactions) and takes its ~11
deliveries out of it, and a map built from 25 rays × 11 deposits is a 3.9 %
estimate.

### 17.5 The sweep: the crossover in `N`, and the 2-D array

The same plate, pitch, launch and stacks, with the facet count changed and the
array kept from x = −24 mm. Three runs, medians; the structural columns — cutoff,
tree, errors, batch counts — are fixed by the configuration and repeat exactly.

| layout | facets | 1 % cutoff | tree hits/ray | deterministic ms | aware one-batch rms | aware batches for 1 % | aware 1 % ms | deterministic / aware |
|---|---|---|---|---|---|---|---|---|
| 1-D | 10 | `1e-4` | 112 | 0.18 (0.17–0.20) | 3.09 % | 10 | 1.0 (0.9–1.1) | **0.19** |
| 1-D | 20 | `1e-4` | 272 | 0.30 (0.26–0.37) | 9.46 % | 90 | 14.9 (14.5–15.3) | **0.02** |
| 1-D | 30 | `1e-7` | 10 435 | 7.65 (7.16–8.02) | 5.53 % | 31 | 7.9 (7.2–8.3) | **1.00** |
| 1-D | 40 | `1e-7` | 19 066 | 14.16 (14.06–14.73) | 3.94 % | 16 | 4.9 (4.8–5.4) | **2.88** |
| 2-D | 26 | `1e-7` | 72 697 | 56.20 (56.15–57.78) | 42.24 % | 1 785 | 224 (219–230) | **0.25** |

The crossover is at **`N = 30`**, where the two schemes cost the same 7.7–7.9 ms
for the same 1 % RMS. (This table's 40-facet row reads 4.9 ms where §17.4 reads
5.2: the two take the best batch from different passes, and the range covers
both.) On either side the deterministic trace wins back the
difference, and for the reason §16.5 found: a small array's map is essentially
converged at a coarse cutoff (`N = 10`: 0.509 % at `1e-4`, 112 interactions per
ray, 0.18 ms), so there is nothing for a sampler to be cheaper than. The 20-facet
row is the *least* kind to the draw of the four — its map is 0.955 % at `1e-4`
and its one-batch error is 9.46 %, the worst of the family, because a 23 mm array
on a 64 mm plate lights the eye's bins unevenly and the energy-weighted rms counts
the light ones. That row would read 0.05 against a plate sized to the array; it is
printed as measured rather than resized.

The 2-D array is the surprise, and it is a negative one. Its tree is 3.3× the
1-D's at `1e-8` and 6× at `1e-10`, and its map needs `1e-7` to converge, so its
deterministic 1 % costs 56 ms — ten times the 1-D's. But the *drawn* estimate on
it is worse still: one batch is 42 % off, needing 1 785 batches. Its drawn ray
deposits **642** times (three of them into a bin that then dominates), and the
deposits are one correlated chain of renormalized weights rather than 642
independent samples: a longer chain is a heavier-tailed estimate, and it buys less
than it costs — the §16.6 mechanism in its purest form so far.

### 17.6 The criterion, against §16.6

§16.6 wrote the criterion as

```text
N(c*)  >=  10 · (e₁/0.01)² · t_batch / τ
```

with `N(c*)` the tree at the coarsest cutoff reaching 1 %, `e₁` a batch's error,
`t_batch` a batch's cost and `τ` the deterministic trace's cost per interaction.
The same three measurements on this array:

- `τ = 1.04 µs` per interaction per 25-ray batch (0.81 ms / 836, 5.86 / 7 537,
  14.67 / 19 464 — the same `τ` on every row, and the same value §16.6 measured on
  the returning fold, so the tracer did not move).
- `e₁ = 3.94 %`, `t_batch = 0.333 ms` at 40 facets.
- `N(c*) = 1.9e4` at `1e-7`.

The demand is `10 · (3.94)² · 333/1.04 = 4.8e4` interactions per ray; the fixture
offers 1.9e4. Predicted ratio `4.8e4/1.9e4 = 2.5`, measured **2.88** — the
criterion is right to 15 %, and it is the criterion rather than the estimator
that decides this target. Read against §16.6's own fixture, the array is 2.5×
closer to a tenfold win than the returning fold was (that plate offered 1.15e5
where it wanted 7.9e5, missing by 7×) and 2.8× short rather than 3.6× short in
the same units, because the drawn estimate's one-batch error here is 3.9 % where
the fold's was 13 %. **The remaining gap is deposit quality, not tree size**: the
array's tree at `1e-10` is 9.2e5, i.e. 20× the demand, but the map stops moving
at `1e-7` because a well-graded out-coupler sends out `1/N` per facet and
`1/40 = 2.5 %` is a *high* weight as these things go. A fixture that satisfied
the inequality would have to deliver through paths attenuated by 4–6 decades
while keeping its drawn chain near 150 interactions; §16.6's closing sentence
already describes it, and nothing in this family is it.

Two readings of the target, as in §16.4, because the workstream's rule and the
report's older "0.1 %-converged row" differ: against the `0.1 %` row (`1e-8`,
92.8 ms, map 0.007 % from converged) the draw takes 0.056 of the deterministic
time and the target is **met by 1.8×**. The 1 % row is the one the workstream
set, so the target's verdict is the miss; the other reading is recorded because a
study that needs a converged map is the case the draw is actually for.

### 17.7 The estimator change

One change, in the roulette half of `trace.rs`, and it is what turned 1.4× into
2.9× on this fixture.

`plan_roulette` used to look one surface ahead: a branch whose next surface was
the eyebox went to `Worth::Split` and was followed exactly. On every earlier
fixture that was enough, because the delivering surface was the next one. Here it
is not: a facet's out-coupled branch meets the *top face* and only then the eye,
so the one-step look-ahead saw a face, said `Draw`, and the draw sampled a
delivery at its own weight. Measured on this bench, with the second step disabled
by a temporary switch and everything else identical:

| look-ahead | hits/ray | deliveries/ray | one-batch rms | batches for 1 % | time for 1 % |
|---|---|---|---|---|---|
| one surface — the estimator of §13 and §16, unchanged | 62 | 1.2 | 66.53 % | 4 426 | 875 ms |
| two surfaces — as committed | 132 | 10.8 | 3.94 % | 16 | **5.2 ms** |

The estimator is **168× cheaper at 1 % RMS** for 2.1× the interactions per ray,
and without it the aware draw would lose to the deterministic trace by 60×.

The change is a second look-ahead step: when the first query answers with a
*refracting* face, refract the branch through it (with the surface's own
media and `snell::refract`, so a total internal reflection short-circuits and
costs nothing) and query once more; if that answer is the eyebox detector, the
branch is a delivery one interaction away and is `Split`. Following a branch is
never a bias — it is what the deterministic trace does with that branch — so the
change is unbiased by construction, and the tests check it rather than assume it:
the scalar and Stokes unbiasedness tests above hold both draws to four standard
errors on 256 seeds, and they are the tests that *fail* if the split is made to
carry the wrong weight. The cost is one extra nearest-hit query on the branches
that reach a face, and it doubles the drawn path's length (132 interactions
against the plain draw's 60) for eleven times the deposits.

`Worth`, `plan_roulette` and the trace loop are otherwise untouched, the
deterministic path does not go through `plan_roulette` at all, and every ledger
digest in `tests/ledger.rs`, every pupil-expansion number, the `fresnel_slab`
throughput and the 40-mirror cascade's are unmoved (§17.8).

### 17.8 Tests added (12 of H2's, three of them ignored)

`tests/facet_array.rs`, 1 599 lines. Nine fast tests plus three ignored benches:

- `the_facet_array_is_a_reflective_waveguide` — the design's arithmetic from the
  geometry alone (θ = 53.13°, tilt = θ/2 = 26.57°, a face hit every 4.00 mm, bands
  at 63.43° and 10.30°, the bands on either side of the film's own 56.54°
  critical angle), the two stacks' reflectances against their stated values, then
  the trace: 11.8 deliveries per ray, a closed ledger, 40 facets whose frames
  face the guided beam, and a coupling face that replaced the launch-end wall.
- `the_ledger_closes_scalar_and_polarized` — all three schemes, then the two
  orthogonal states against the scalar ledger (they book it twice, to 1.8e-4 of
  it, which is the §13.9 polarized note and not a new one).
- `every_facet_is_met_from_both_sides_at_the_two_bands` — 382 recorded paths:
  hit counts per band and per side of the facet normal, and how many facets are
  met in both bands.
- `the_ghosts_are_counted_and_land_where_the_geometry_says` — the same array
  rebuilt with a two-band model of its own stacks whose ghost band is switched
  off; the delivered difference, the bins that move, and the light the ghost band
  adds.
- `the_out_coupled_pupil_is_roughly_uniform` — min/max, the nine-point ratio and
  occupancy, and the ungraded array measured against them so the grading's worth
  is a number and not a claim.
- `the_branch_count_against_the_cutoff` — §17.2's 1-D table, asserted
  non-decreasing, with the ledger closed on every row.
- `the_scalar_roulette_mean_is_the_converged_map` — 256 seeds × 3 rays, both
  draws within four standard errors of the converged map on the bins holding
  1 %, and the aware mean closer than the plain one on the same rays.
- `the_polarized_roulette_mean_is_the_converged_map_in_the_stokes_parameters` —
  the same for the energy and `S₀..S₃`; `S₀` is the energy map to 1e-9.
- `the_two_axis_layout_turns_x_into_y_towards_the_eye` — the 2-D array: the turn
  normal is an in-plane 45° mirror to 1e-12, the array traces 23 031 interactions
  per ray at `1e-6`, delivers 0.213 of the input, and its map is spread along y.
- `error_against_time_on_the_facet_array` (ignored) — §17.3's tables, the
  convergence check on the reference (1e-10 against 1e-9: 0.0093 % RMS) and the
  ledger lines.
- `the_target_table` (ignored) — §17.5, one row per facet count plus the 2-D
  array, with the deterministic cutoff found by walking the ladder down.
- `the_tree_size_table` (ignored) — §17.2, 1-D and 2-D.

`plate.rs` gains `FacetSpec`, `FacetRow`, `FacetArrayBuilder`, `FacetArray`,
`CouplingFace`, `OutCouplingFacet`, `out_coupling_facet`, `turning_normal` and
`FACET_EDGE_MARGIN_MM`; `CascadeBuilder` and `SlabBuilder` are unchanged, and
`lib.rs` re-exports the new names. The crate is 176 tests (54 unit, 122
integration), 20 of them ignored; 12 are this subsection's, seven more are
§17.9's, and the count includes H1's `tests/coating_calls.rs`, which landed in
the same tree. (An earlier draft of this line said 221, which counted nothing
that exists; the numbers here are counted from `cargo test -p
taffeta-waveguide`.)

Nothing else in `src/` moved, so the §17.3 proportions and the Phase G throughput
numbers hold: `fresnel_slab` 3.81–3.87 M rays/s, the 40-mirror cascade 694–749 k
rays/s under the BVH, the expansion fixture 3.06 M rays/s, and the ledger digests
of `tests/ledger.rs` still match bit for bit.

### 17.9 Tracing to a target error, 2026-12-11

The owner's H2b: an option that takes a target relative RMS error on the eyebox
map, and keeps tracing batches until the error — estimated from the spread
between the batches, with no reference map anywhere in the loop — is at or below
it.

**The API, as committed.** These names are public and H3 binds them, so they are
stable from here.

- `TargetError { rms, batch_rays, min_batches, max_rays, max_time }` in
  `trace.rs`, with `TargetError::new(rms)`, four `with_*` setters, `Default`
  (1 %, 25 rays a batch, 16 batches, 100 000 rays, no time cap) and a public
  `validate()`.
- `Tracer::trace_to_target(&self, rays, &Eyebox, &TargetError) ->
  Result<TargetedTrace>` — scalar — and
  `Tracer::trace_to_target_polarized(&self, rays, &Eyebox, &JonesVector,
  &TargetError)`, which stops on the map's `S₀`.
- `TargetedTrace { map, error, relative, rms, bins, rays, batches, outcome,
  seconds }`: the mean map over the batches, the estimated standard error per
  bin (absolute and relative to the bin's own mean), the RMS of the relative
  ones, the bins it was taken over, the rays and batches used, and
  `TargetOutcome { Met, RayCap, TimeCap }` with a `met()` short form.
- `MapSpread` and `MapError` in `eyebox.rs`, with `REPORT_THRESHOLD = 0.01`:
  the estimator and the measurement share one selection and one weighting — the
  bins holding at least 1 % of the map, weighted by the map itself, exactly the
  definition every other table in this report uses. `MapSpread` is Welford, so a
  loop of four thousand batches stores no maps; `Eyebox::bins` and
  `Eyebox::stokes_bins` are the flat views the two fold over.

The loop: a batch is the first `batch_rays` of the bundle, cycled when the bundle
is shorter, so every batch has the same launch composition and the spread is the
sampler's variance and not the source's; batch `b` is seeded from
`Rng::stream_seed(base, b)` and binned into a fresh copy of the eyebox
definition; the caps are checked *before* a batch, so one batch is always traced
and a zero time cap still answers with a map; a met target wins over a cap,
because the estimate is read as soon as it is made. A deterministic
configuration is refused — it has no spread to estimate, and reporting a zero
error for it would be a lie.

**Why `min_batches` defaults to 16.** The estimate is `s/√B` over `B` batches, so
it is itself a random variable with a relative 1σ of about `1/√(2(B − 1))`:
**27 % at 8 batches, 24 % at 10, 21 % at 12, 18 % at 16, 13 % at 32**. Sixteen is
the smallest count whose own noise is under a fifth of a 1 % target — below it a
"met" mostly says the draw came out low. It is also the count §17.4's fixed row
used, so the two are directly comparable.

**The estimate is calibrated, on both fixtures.** On the plate, 16 seeds of the
eyebox-aware draw, the error of each map against §17.3's converged reference,
`declared` being the spread's own standard error:

| batches | declared per batch | measured per batch | declared | measured | median measured |
|---|---|---|---|---|---|
| 8 | 7.21 % | 6.90 % | 2.549 % | 2.440 % | 2.327 % |
| 16 | 7.95 % | 8.35 % | 1.986 % | 2.086 % | 1.697 % |
| 32 | 7.68 % | 9.84 % | 1.357 % | 1.739 % | 1.766 % |
| 56 | 7.66 % | 10.52 % | 1.024 % | 1.405 % | 1.516 % |
| pooled 4 × 128 | — | — | — | 0.513 % | worst bin 2.3 se from the reference |

The declared and the measured agree to within 5 % at 8 and 16 batches, and the
spread runs 22–27 % low at 32 and 56 — where the measurement is a mean of
absolute deviations with a heavy tail, so it can sit above the RMS a spread
estimates. The pooled map of 4 × 128 batches (12 800 rays) is 2.3 standard errors
from the converged one over eight bins, which is where an unbiased draw sits;
nothing here reports a bias the §17.3 table did not already have.

The reduced fixture is the fast, not ignored test: 64 seeds × 3 rays with
`min_batches` 8 and a **10 %** request, where estimated **6.96 %** meets measured
**6.15 %** (ratio 1.13), the per-bin declared standard error is 1.01–1.13 of the
empirical spread over the reported bins, and **62 of 64** seeds' maps measure at
or below the request. The polarized loop on the same fixture, `S₀`
against the energy reference, 16 seeds: 7.28 % estimated against 6.94 % measured
(ratio 1.05), all met.

**The finding: a measured 1 % target costs more than the deterministic trace.**
Three complete runs, the medians of three traces each, the deterministic rows
traced in the same session so the comparison is an A/B. The reference is the
deterministic map at `1e-8` — 0.007 % from the `1e-9` that §17.3 used, so the
measured column is comparable with that table to well inside its last digit.

| row | rays | time (ms) | measured | estimated |
|---|---|---|---|---|
| fixed 16 batches — §17.4's figure | 400 | 5.11 (5.08–5.63) | 2.964 % | — |
| deterministic `1e-6` | 25 | 6.19 (6.01–6.66) | 1.562 % | — |
| deterministic `1e-7` | 25 | 14.78 (14.20–15.83) | 0.584 % | — |
| **request 1 %, adaptive** | **1 400** (1 400–1 775) | **26.13** (25.82–30.80) | **0.549 %** | 0.995 % |
| request 0.5 %, adaptive | 5 400 (5 400–5 900) | 99.3 (89.0–107; one loaded run 241) | 0.399 % | 0.499 % |

At a 1 % request the loop stops after 56 batches (63 and 71 on the other two
seeds) and its map measures 0.549 %, i.e. it lands where it says. But §17.4's
5.2 ms was 16 batches chosen by rescaling the one-batch error as `1/√B`, and the
plate's per-batch error is **7.7 %** — the table above says so in both columns,
7.2–8.0 % declared and 6.9–10.5 % measured — so 1 % needs `(7.7)² ≈ 59` batches
and not 16; the loop stopped at 56. The 3.94 % that
rescaling used was `0.697 % × √32`: one 32-batch row whose error was about twice
as lucky as the batch spread says. §17.5's crossover in `N` and the 2.8× headline
for `N = 40` inherit that optimism. **At a measured 1 % target the deterministic
trace at `1e-7` is 1.8× cheaper than the loop on this fixture (14.8 ms against
26.1 ms)**, so the draw's advantage over the deterministic trace on the facet
array does not survive a self-calibrated target — the same verdict §17.6 already
reached from the other side, by the criterion rather than by the estimator.

The estimator is not what costs: it agrees with the measurement at 8 and 16
batches and is 25 % conservative at 56, and `τ` is unmoved — the drawn ray is
still 131 interactions, so a batch is 0.47 ms against `measure`'s 0.32 ms, the
difference being the accumulation, the map extraction and one `Eyebox` clone.
**Deposit quality is the whole story, and the batch spread is the only honest
way to see it.**

**A request set at the achievable error is met on every seed and honoured by
about half the maps.** The loop stops at its *first* crossing, so the estimate it
stops on is a low one. 128 seeds of the reduced fixture, 8 batches of grace:

| request | met, by the estimate | measured at or below | within 1.25× | median batches |
|---|---|---|---|---|
| 10 % | 128/128 | 123/128 | 126/128 | 8 |
| 5 % | 128/128 | 80/128 | 121/128 | 14 |
| 3 % | 128/128 | 59/128 | 76/128 | 42 |

At 10 % — comfortably above the ~6 % that eight 3-ray batches reach — the
certificate holds 96 % of the time. At 5 % and 3 % it is a coin flip on the map
and right within a quarter of the request in 95 % and 59 % of seeds, which is the
first-crossing selection and not the estimator: the stopping rule reads the
lowest estimate it has seen, by definition. A study that needs the *map* at 1 %
should ask a little tighter than it needs, raise `min_batches`, or read
`MapError` against a converged reference. The `min_batches` floor exists so the
same trap is not sprung by the estimate itself.

**The loop's own numbers, as the option reports them.** On the plate at 1 %, per
seed, `TargetedTrace` carries `rms` 0.993–0.997 % against a request of 1 %,
`bins` 8 of 8 — every bin of this fixture's map holds more than 1 % of it, where
the reduced fixture reports 5 of 8 — `rays` 1 400–1 775, `batches` 56–71,
`outcome` `Met`, and `seconds` 22–28 ms. The 0.5 % request
takes 5 400 rays and 216 batches: the cost of an error is a factor of four in
rays for a factor of two in error, which is the `1/√B` the whole scheme rests on.

**Tests.** `tests/facet_array.rs` gains three fast tests and two ignored benches:
`the_target_estimate_matches_the_measured_error` (the reduced fixture: the
calibration above, the per-bin declared-against-empirical check, and the
polarized `S₀` loop); `the_caps_stop_the_loop_and_say_the_target_was_not_met` (a
1e-9 request stopped at 30 rays after 10 batches, a zero time cap stopped after
one batch with an infinite estimate, and a met target reports `Met` rather than
its cap); `invalid_targets_are_errors` (zero, negative, NaN and infinite targets,
a batch of no rays, one batch, a cap below one batch, and a deterministic
configuration); `trace_to_target_on_the_facet_array` (this subsection's first two
tables); `target_requests_on_the_reduced_fixture` (the binding-request table).
`eyebox.rs`'s own unit tests gain two: a two-batch spread against the closed form
`s² = (a − b)²/2` with `se = |a − b|/2`, and a map error whose worst bin holds a
part in 10^4 and is therefore not reported.

### 17.10 What is left

- **The 10× target is still missed, and now for a stated reason.** The criterion
  of §16.6 predicts 2.5× where the fixture measures 2.9×; a fixture that meets it
  needs a drawn chain of ~150 interactions that delivers through 4–6 decades of
  attenuation. The 2-D array has the tree for it (5.6e6 at `1e-10`) and the wrong
  drawn estimator: 642 correlated deposits per ray, one batch 42 % off. The next
  thing to try there is *splitting at the turn facets*, whose two branches both
  stay guided: following both would make the drawn trace a small tree instead of
  a chain, which is exactly the trade the criterion measures. It is not attempted
  here because it needs its own variance study to say whether the extra branches
  are cheaper than the variance they remove, and the honest answer on the 1-D
  array is that they are not.
- **A better grading for `N = 20`.** That row's one-batch error (9.46 %) is three
  times the 40-facet array's, because a short array on a long plate lights the
  bins unevenly. Sizing the plate to the array is the obvious fix and changes what
  the row measures, so it is left printed as it stands.
- **The end of the array.** 29 % of the input reaches the rim and 18 % leaves
  through the faces: the array delivers 0.50 where a product needs 0.8+. The
  facets' out-coupling stops at the last facet and the ghosts that leave the
  array footprint are lost. A real design blackens the rim exactly as this
  fixture does, so the number is honest, but it is the fixture's weakest optical
  claim: the arrays here are not uniform-and-efficient, only uniform.
- **The turn facets' coat** in the 2-D array is a Bragg ladder in pairs, not a
  design: it is a fixture, not a product part, and it is stated as such in
  `tests/facet_array.rs`. A real corner-turn needs the angle-selective treatment
  the out-coupler gets, in the other band.
- **H1's in-flight edit** blocked the whole workspace build for about three
  minutes (the fused `Coating` door was mid-edit in `taffeta-coatings`), and the
  numbers above are all taken after it landed. `cargo test --workspace` (850
  passed, 0 failed, 37 ignored), `cargo clippy --workspace --all-targets` (0 warnings) and
  `cargo doc --workspace --no-deps` (0 warnings in this crate; H3's in-flight
  `taffeta-py/src/facets.rs` had three unresolved intra-doc links at the time of
  writing, none of them here) are as clean as the shared tree allows.
- **The target loop (§17.9) has no per-batch speed to give.** Its 0.47 ms a batch
  is `measure`'s 0.32 ms plus the accumulation, one map extraction and one
  `Eyebox` clone, and 1 % on the plate is 56 batches whatever the bookkeeping
  costs. What a faster loop would need is *fewer deposits per batch*, i.e. the
  estimator change §17.7 found, not a cheaper loop.
- **A bias the spread cannot see.** §17.9's plate table has the measured error
  running 22–27 % above the declared one at 32 and 56 batches, while the pooled
  12 800-ray map is 2.3 standard errors from the reference over eight bins. The
  honest reading is that the difference is the tail of the measurement, not a
  bias — but "the spread measures noise, and only noise" is worth pinning with a
  fixture whose map is *known* to be biased, so the loop's blind spot is a test
  rather than a sentence.
- **A request at the achievable error is met by the estimate, not by the map.**
  §17.9's last table: at 5 % on the reduced fixture the loop declares 3.77 % where
  the map measures 4.41 %, and only 63 % of seeds land at or below the request.
  That is the first-crossing selection, not the estimator — the loop stops on the
  lowest estimate it has seen. The textbook answer is a stopping rule on a lower
  confidence bound rather than on the point estimate, which costs the extra
  batches the owner's rule was meant to avoid; the request should instead be set
  a little tighter than the error a study needs.

## 18. Phase I (I-num): self-intersection by surface identity, 2026-12-11

The fixed `TraceConfig::t_min` of 1e-9 mm is gone as a default. The guard against a
ray re-hitting the surface it has just left is now the **surface's identity** plus,
where that is not enough, the **ray's own coordinates**:

- `SceneSurface::rehit` classifies each surface once, when it is built
  (`Rehit::of`): `Never` when the vertex curvature is exactly zero and the sag and
  sag gradient are exactly zero at nine points of the aperture footprint. Every
  face, mirror and facet of `SlabBuilder`, `CascadeBuilder` and
  `FacetArrayBuilder` is a plane over its aperture, so every one of them is
  `Never`, and a `Never` surface is left out of the search by id — exact, because a
  straight ray meets a plane once. That is also the only way to *leave* a plane,
  which answers `t = 0` to a ray standing on it.
- A surface that can be met again keeps a floor of `Ray::origin_resolution`:
  eight ulps of the hit point's largest coordinate over the direction's length.
  1.8e-13 mm at 100 mm, 1.8e-11 mm at 1e4 mm — the distance the scene's own
  coordinates resolve there, rather than a constant.
- `TraceConfig::t_min` is now an **override**: a positive value restores the old
  behaviour exactly (one fixed floor, every surface considered) and doubles as the
  A/B switch. `SceneSurface::with_rehit` overrides the classification.

The rest of the change is plumbing: `Scene::nearest_avoiding(ray, t_min, skip,
scratch)` and `BroadPhase::nearest_avoiding` (defaulted, so an outside
implementation still works) carry the id, `consider` compares it before touching
the frame, and both pending stacks carry `from: Option<usize>`. The roulette
look-ahead obeys the same rule, which is what keeps `Worth::Split`'s answer equal to
what the trace then finds.

### 18.1 The two regressions, and the measurement that did not reproduce

`tests/self_intersection.rs`:

| Test | Old `t_min = 1e-9` | Identity + ulp floor |
|---|---|---|
| two planes 1e-10 mm apart (a cemented interface, a facet on a face) | absorbed 0.0, **escaped 1.0**: the gap was invisible | **absorbed 1.0** |
| a curved surface's own re-hit at 51 mm / 1.005e4 mm | excluded | excluded, at 13–115× the measured re-hit (6.983e-15 / 1.560e-13 mm) — a bound, not a constant |

The far-coordinate half of the item does not reproduce on this crate's fixtures: a
plane answers `t = 0` exactly, and a curved surface's re-hit is 1.6e-13 mm even at
10 m, because `origin + t·d` and the frame round trip are exact to a couple of ulps.
A `f64` resolves more than a nanometre only past about 1e8 mm, so the old floor was
1e5× away from failing at any realistic scale. What the ulp floor buys is the bound:
§16.4 of `taffeta-seq/MILESTONE.md` has the table and the reasoning.

### 18.2 Cost, and the bonus

The rule removes one intersection per hop on a scene of planes, and that is worth
more than the bookkeeping. Interleaved A/B in one release process, five pairs
alternating which rule goes first, 2 000 rays each
(`the_cost_of_leaving_the_surface_just_touched`):

| Fixture | Old floor, ns/ray | Identity rule, ns/ray | Ratio |
|---|---|---|---|
| 40-mirror cascade | 2 287.7 / 2 992.6 (two runs) | 2 036.4 / 2 561.7 | **0.890 / 0.856** |
| facet array, 8 facets | 1 538 117 / 1 570 289 | 1 337 645 / 1 404 208 | **0.870 / 0.894** |

**11–14 % faster** on both. The absolute columns move by 30 % between the two runs
(another worker benchmarking the same machine), which is why the ratio is taken
inside one process with both orders measured. The same test asserts the two rules
give the same `interactions` and bit-identical `delivered` energy on all 2 000 rays,
and `the_rule_does_not_change_a_built_fixture` compares the two searches hop by hop,
`t` bit for bit, on 200 rays through a facet array.

### 18.3 Path records now carry their length

`PathStep` gained `segment_mm` and `n_before`, and `PathRecord` gained
`path_mm()` and `opl_mm()`: both are `CompensatedSum` totals, accumulated once in
the readout, so a trace with recording off pays nothing for them.
`tests/path_length.rs` guides a ray 666 times across a 1 m plate at 45° —
1 411.7 mm of path, 2 470.5 mm of optical path — and measures the sums against an
exactly-summed reference: a plain `+=` is off by **3.183e-12 mm**, the record's own
sum is **bit-exact**.

### 18.4 What did not move

Every ledger and digest in this crate: `tests/ledger.rs`, the 40-mirror cascade, the
facet array (§17), the graded 2-D expander, the polarized Stokes sums
(`Σ 151.980000` on the expansion plate), the roulette look-ahead and
`trace_to_target`. Nothing was re-pinned, and no `PathRecord` consumer broke: the
two new fields are additive and `taffeta-py` reads the old ones unchanged.

The head-line speeds on a shared machine, for the coordinator's quiet re-measure:
Fresnel slab **4.02 M rays/s** (Phase H: 3.73–3.84 M), waveguide polarized/scalar
**1.37×** (Phase H: 1.38× on 61.0 ms scalar against 83.6 ms polarized).

The accuracy side of Phase I — the compensated optical path, the sequential OPD, and
what each does and does not fix — is §16 of `taffeta-seq/MILESTONE.md`.

## 19. Phase J3: learned roulette survival probabilities

`TraceConfig::with_roulette_sampling` selects `Plain`, `EyeboxAware` or
`Guided`. The default remains `EyeboxAware`, which uses the original
weight-proportional draw if no detector is configured. Guided roulette uses
the target call's `Eyebox` as its detector and training extent. A fixed-size
bundle with a configured detector trains on one extra ray per 32 input rays.
`Tracer::with_guide` supplies a frozen table for a bundle, target loop or
single-ray trace. `RouletteGuide::new` and `set_score` allow custom tables.

The pilot uses the existing two-step plans and draws by physical branch
power. It links each sampled choice to its parent decision and propagates the
downstream in-map eye energy backwards once per pilot ray. A cell stores the
RMS return relative to the selected branch's transported power immediately
after sampling, requiring at least four pilot visits before freezing a cell
score (cells with fewer visits remain unknown and fall back to the local
power-weighted mean). The frozen table uses 256 bytes per surface for four
ordinary branch kinds, eight bins in absolute incidence cosine and two
incident sides. Diffraction orders have sparse entries keyed by order and
transmission/reflection side. When at least one branch at a hit has a learned
score, the main draw mixes 79.9% of the usual drawable-power distribution,
20% of the power times the learned score, and 0.1% of a uniform floor over
positive-power candidates; when no branch at a hit has a learned score, it
uses the drawable-power distribution directly without floor distortion.

For each sampled child, its probability times the reciprocal weight update is
one, and that reciprocal weight is folded directly into the surviving branch's
energy (and field amplitude in polarized mode). Deterministic look-ahead
splits retain their own power. Because the energy cutoff sees the transported
weight — matching `Plain` and `EyeboxAware` — guided roulette at the design
cutoff (`1e-4`) converges to the same converged (`1e-9`) map rather than to
the biased `1e-4` deterministic map. The signed
`TraceResult::roulette_adjustment` accounts for the difference between
drawable power and the realized reweighted survivor in the per-ray ledger, so
every ray's ledger closes to round-off.

The target loop spends up to 1/32 of the ray cap on training, limited to the
larger of 64 rays and two batches, with room reserved for at least one main
batch. The time cap is also checked between pilot rays.
`TargetedTrace::rays` and `seconds` include the pilot.
`TargetedTrace::pilot_rays` reports its size. Only independent main batches
with the frozen table contribute to the map and its spread.

### Calibration and stopping rule

Two separate issues made round 1's stopped error estimates optimistic:

1. **Physical-power cutoff bias in `Guided`.** Applying `energy_cutoff = 1e-4`
   to unweighted physical power instead of transported weight caused `Guided`
   at the Phase H cutoff to converge to the `1e-4` deterministic map rather
   than the `1e-9` reference: fixed-batch measurements plateaued at 2.2% RMS
   on 40 facets, 28.0% on 2-D facets, and 2.0% on the returning fold, with
   0/16 seeds under 1.0% on all three fixtures. Folding `1/p` into the
   transported branch weight eliminates that bias completely.
2. **First-crossing stopping on a 1σ point estimate.** Even when fixed-batch
   `MapSpread` is well-calibrated, stopping at the first batch where
   `spread.rms() <= target.rms` only covers ~68–72% of realizations under a
   1σ RMS bound and suffers downward optional-stopping bias on `s`.

**API (`StopRule` and `TargetError::with_stop_rule`).** To preserve Phase H's
default cost and semantics while offering per-run coverage when needed,
`TargetError` carries `pub stop_rule: StopRule` with `TargetError::with_stop_rule`:

- **`StopRule::Estimate` (default):** reproduces pre-J3 Phase H behaviour
  exactly — stops as soon as `batches >= min_batches` and `spread.rms() <=
  target.rms`. Median-calibrated with the lowest ray cost (40-facet
  `EyeboxAware` returns to 1,475 rays / 22.6 ms over 24 seeds).
- **`StopRule::Conservative` (opt-in):** stops when `1.40 * rms <= target` at
  `batches == min_batches` (no sequential peeking), or when
  `1.50 * (1 + 1 / sqrt(2 * (B - 1))) * rms <= target` holds for three
  consecutive batches once `batches > min_batches`. Achieves ≥ 87.5% per-run
  coverage within 1.1× of the request across all three fixtures at roughly
  2.4× the ray count of `StopRule::Estimate`.

`TargetedTrace::rms` always reports the uninflated standard error
`spread.rms()` under both rules. **How to choose:** use the default
`StopRule::Estimate` for design sweeps and median-calibrated budgets where
Phase H's ray cost matters; opt into `StopRule::Conservative` when a single
run must land near or below the requested error with high probability.

All existing H2b calibrated tests pass unchanged against the default. Two new
fast tests in `tests/facet_array.rs` pin both rules:
`default_stop_rule_matches_pre_j3_first_crossing` (exact seed- and
batch-count equivalence to the pre-J3 loop) and
`stopping_rule_honours_binding_target_for_aware_and_guided` (≥ 80% coverage
within 1.1× of a binding 5% request under `StopRule::Conservative`).

Run `cargo test --release -p taffeta-waveguide --test facet_array --test
roulette_loop guided_calibration_table -- --ignored --nocapture
--test-threads=1`. Fixed-batch calibration over 24 seeds (`CUTOFF = 1e-4`,
reference `1e-9`):

| Fixture | Proposal | Batches | Declared RMS | Measured RMS | Ratio (decl/meas) | Median meas | Max meas |
|---|---|---:|---:|---:|---:|---:|---:|
| 40 facets | aware | 16 | 1.900% | 1.538% | 1.235 | 1.423% | 2.894% |
| 40 facets | aware | 32 | 1.352% | 1.090% | 1.241 | 0.978% | 1.681% |
| 40 facets | aware | 64 | 0.959% | 1.002% | 0.956 | 0.826% | 2.533% |
| 40 facets | guided | 16 | 1.979% | 1.680% | 1.178 | 1.347% | 3.545% |
| 40 facets | guided | 32 | 1.399% | 1.199% | 1.166 | 1.164% | 1.936% |
| 40 facets | guided | 64 | 0.988% | 1.046% | 0.944 | 0.937% | 2.796% |
| 2-D facets | aware | 16 | 8.344% | 8.453% | 0.987 | 7.489% | 13.881% |
| 2-D facets | aware | 32 | 5.745% | 5.458% | 1.053 | 4.692% | 9.881% |
| 2-D facets | aware | 64 | 4.033% | 4.060% | 0.993 | 3.712% | 6.877% |
| 2-D facets | guided | 16 | 8.350% | 8.440% | 0.989 | 7.482% | 13.859% |
| 2-D facets | guided | 32 | 5.764% | 5.651% | 1.020 | 5.097% | 11.893% |
| 2-D facets | guided | 64 | 4.053% | 4.034% | 1.005 | 4.159% | 6.767% |
| Returning fold | aware | 16 | 2.866% | 3.374% | 0.849 | 2.648% | 7.053% |
| Returning fold | aware | 32 | 1.985% | 2.081% | 0.954 | 1.620% | 4.308% |
| Returning fold | aware | 64 | 1.401% | 1.264% | 1.108 | 1.074% | 2.183% |
| Returning fold | guided | 16 | 3.044% | 3.397% | 0.896 | 2.672% | 7.019% |
| Returning fold | guided | 32 | 2.123% | 2.076% | 1.022 | 1.537% | 3.931% |
| Returning fold | guided | 64 | 1.505% | 1.331% | 1.131 | 1.066% | 2.172% |

Stopped 1% target over 24 seeds under both rules (`CUTOFF = 1e-4`,
`TargetError::default()`, pilot included in rays and time; indicative
timings on the shared machine):

| Fixture | Rule | Proposal | Rays median [range] | Time ms [range] | Met | ≤ 1.0% | ≤ 1.1% | Declared med | Measured med [range] |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
| 40 facets | estimate | aware | 1,475 [1,125–1,950] | 22.63 [16.36–29.05] | 24/24 | 18/24 | 20/24 (83.3%) | 0.994% | 0.780% [0.323–2.516%] |
| 40 facets | estimate | guided | 1,614 [1,314–2,164] | 26.12 [23.22–33.95] | 24/24 | 15/24 | 20/24 (83.3%) | 0.996% | 0.889% [0.349–2.568%] |
| 40 facets | conservative | aware | 3,725 [3,125–4,725] | 60.42 [47.04–89.35] | 24/24 | 20/24 | 21/24 (87.5%) | 0.623% | 0.573% [0.169–1.349%] |
| 40 facets | conservative | guided | 3,964 [3,339–4,964] | 56.88 [48.34–69.83] | 24/24 | 20/24 | 23/24 (95.8%) | 0.623% | 0.530% [0.255–1.259%] |
| 2-D facets | estimate | aware | 9,351 [8,991–9,594] | 158.58 [153.16–164.31] | 24/24 | 15/24 | 17/24 (70.8%) | 1.000% | 0.967% [0.377–1.702%] |
| 2-D facets | estimate | guided | 9,433 [9,046–9,946] | 140.95 [137.66–147.95] | 24/24 | 15/24 | 17/24 (70.8%) | 1.000% | 0.973% [0.539–1.644%] |
| 2-D facets | conservative | aware | 21,897 [20,889–22,302] | 370.57 [349.28–378.36] | 24/24 | 21/24 | 24/24 (100%) | 0.657% | 0.780% [0.400–1.093%] |
| 2-D facets | conservative | guided | 22,024 [21,187–22,411] | 328.33 [319.11–337.32] | 24/24 | 21/24 | 23/24 (95.8%) | 0.657% | 0.790% [0.375–1.100%] |
| Returning fold | estimate | aware | 3,150 [2,600–4,100] | 51.47 [43.51–67.67] | 24/24 | 21/24 | 21/24 (87.5%) | 0.997% | 0.534% [0.177–1.739%] |
| Returning fold | estimate | guided | 3,539 [3,064–4,664] | 55.07 [48.83–71.18] | 24/24 | 21/24 | 21/24 (87.5%) | 0.998% | 0.624% [0.187–2.030%] |
| Returning fold | conservative | aware | 7,850 [6,750–9,350] | 129.13 [109.87–152.15] | 24/24 | 23/24 | 24/24 (100%) | 0.637% | 0.429% [0.109–1.061%] |
| Returning fold | conservative | guided | 8,889 [7,864–10,364] | 132.56 [117.44–152.74] | 24/24 | 23/24 | 24/24 (100%) | 0.639% | 0.460% [0.102–1.004%] |

Under `StopRule::Estimate`, every fixture is median-calibrated (medians
0.53–0.97%), while 2-D facets land at 70.8% ≤ 1.1% with tails up to 1.70%.
Under `StopRule::Conservative`, every row clears ≥ 87.5% ≤ 1.1% and keeps
medians in 0.43–0.79% at 2.34–2.53× the rays.

### Measurements (Phase H configuration)

Run `cargo test --release -p taffeta-waveguide --test facet_array --test
roulette_loop guided_target_table -- --ignored --nocapture --test-threads=1`.
Every draw row uses the Phase H configuration: `CUTOFF = 1e-4`,
`TargetError::default()` (1% RMS, 25 rays/batch on 40 facets and returning
fold, 9 rays/batch on 2-D, `min_batches = 16`, `max_rays = 100,000`), and the
deterministic `1e-9` reference. Medians and ranges are over five seeds
(1007–1011), with the pilot included in rays and time. Timings on the shared
machine are indicative.

| Fixture | Rule | Proposal | Rays median [range] | Pilot | Time ms [range] | Declared RMS | Measured RMS [range] | Met |
|---|---|---|---:|---:|---:|---:|---|---:|
| 40 facets | — | deterministic `1e-7` | 25 | 0 | 12.74 | — | 0.589% | — |
| 40 facets | estimate | plain | 100,000 [100,000–100,000] | 0 | 505.45 [492.15–511.19] | 1.257% | 1.272% [1.011–1.841%] | 0/5 |
| 40 facets | estimate | eyebox-aware | 1,575 [1,350–1,600] | 0 | 23.96 [20.96–24.92] | 0.991% | 1.127% [0.407–1.423%] | 5/5 |
| 40 facets | estimate | guided | 1,639 [1,539–1,964] | 64 | 26.55 [24.09–29.98] | 0.993% | 0.977% [0.365–1.297%] | 5/5 |
| 40 facets | conservative | eyebox-aware | 3,750 [3,550–3,925] | 0 | 59.19 [56.15–66.08] | 0.623% | 0.875% [0.375–1.194%] | 5/5 |
| 40 facets | conservative | guided | 3,989 [3,689–4,139] | 64 | 56.96 [52.35–59.09] | 0.623% | 0.749% [0.320–1.059%] | 5/5 |
| 2-D facets | — | deterministic `1e-7` | 9 | 0 | 52.56 | — | 0.235% | — |
| 2-D facets | estimate | plain | 99,999 [99,999–99,999] | 0 | 1,076.96 [1,072.12–1,085.31] | 1.638% | 1.017% [0.718–1.991%] | 0/5 |
| 2-D facets | estimate | eyebox-aware | 9,252 [8,964–9,675] | 0 | 163.69 [157.95–170.48] | 1.000% | 0.630% [0.534–1.425%] | 5/5 |
| 2-D facets | estimate | guided | 9,334 [9,037–9,739] | 64 | 142.21 [136.11–144.65] | 1.000% | 0.752% [0.591–1.439%] | 5/5 |
| 2-D facets | conservative | eyebox-aware | 21,789 [21,069–21,987] | 0 | 369.70 [364.30–386.52] | 0.657% | 0.847% [0.537–1.097%] | 5/5 |
| 2-D facets | conservative | guided | 21,961 [21,178–22,042] | 64 | 331.62 [317.82–341.16] | 0.657% | 0.823% [0.538–1.255%] | 5/5 |
| Returning fold | estimate | plain | 100,000 [100,000–100,000] | 0 | 797.29 [790.39–809.06] | 1.403% | 0.954% [0.888–1.734%] | 0/5 |
| Returning fold | estimate | eyebox-aware | 3,475 [2,925–3,650] | 0 | 55.78 [47.20–59.11] | 0.999% | 0.573% [0.289–1.524%] | 5/5 |
| Returning fold | estimate | guided | 4,064 [3,564–4,289] | 64 | 62.14 [55.05–64.03] | 0.996% | 0.787% [0.227–1.520%] | 5/5 |
| Returning fold | conservative | eyebox-aware | 8,050 [7,625–8,375] | 0 | 130.05 [123.52–137.11] | 0.638% | 0.317% [0.181–1.199%] | 5/5 |
| Returning fold | conservative | guided | 8,864 [8,839–9,464] | 64 | 133.76 [128.63–138.41] | 0.640% | 0.438% [0.150–1.251%] | 5/5 |

**Improvement tried and verdict against the plan's targets.** With the
original 50% learned mix and no minimum pilot sample count (after fixing the
cutoff bias), `Guided` used 9% more rays than `EyeboxAware` on 2-D facets
and 17.5% more on the returning fold, and had heavier tails on 40 facets
because sparsely sampled cells with false zero returns halved branch
probabilities and inflated weights by `2^k` along deep paths. Changing to a
conservative 20% learned mix, requiring `MIN_PILOT_SAMPLES = 4` before
trusting a cell, and falling back to pure `baseline` (no uniform floor
distortion) when no branch at a hit has a learned score eliminated the 2-D
ray regression (9,433 vs 9,351 rays over 24 seeds, +0.9%, and 11% faster in
wall time from look-ahead hit caching) and reduced returning-fold ray
overhead from +17.5% to +12.3%.

**Guided roulette missed all three plan targets** under both stopping rules
(24-seed medians, `StopRule::Estimate` / `StopRule::Conservative`):
- **40 facets (target: faster than deterministic 12.7 ms):** 26.1 ms / 1,614
  rays (`Estimate`) and 56.9 ms / 3,964 rays (`Conservative`), against
  `EyeboxAware` at 22.6 ms / 1,475 rays and 60.4 ms / 3,725 rays — **missed**.
- **2-D facets (target: ≥ 2× fewer rays than `EyeboxAware`):** 9,433 vs 9,351
  rays (`Estimate`, 1.01×) and 22,024 vs 21,897 rays (`Conservative`, 1.01×)
  — **missed** (wall time is 11% faster from look-ahead hit caching: 141.0 vs
  158.6 ms and 328.3 vs 370.6 ms).
- **Returning fold (target: not worse):** 3,539 vs 3,150 rays (+12.3%, 55.1 vs
  51.5 ms, `Estimate`) and 8,889 vs 7,850 rays (+13.2%, 132.6 vs 129.1 ms,
  `Conservative`) — **missed** (+12–13% rays, +3–7% time).

The physical reason is clear from what the table learned: because
`EyeboxAware`'s two-step look-ahead already settles every direct delivery
(`Worth::Split`) and every dead wall/escape (`Worth::Edge`, `Worth::Escape`),
the remaining `Worth::Draw` decisions have nearly flat continuation value per
unit power. On 40 facets, the guided beam already carries ~98% of the
drawable power; on 2-D facets, both branches at a turn facet deliver to the
eyebox with similar return per unit power (the variance is from picking one
turn facet per ray, which needs splitting rather than survival probabilities,
as §17.10 noted); on the returning fold, only two diffraction cells are
sampled. Guided roulette therefore lands as an opt-in mode, with
`EyeboxAware` remaining the default.

### Accuracy and J2

The 256-seed reduced facet tests train a separate guide per seed, compare the
scalar map (reported bins) and Stokes totals with the converged `1e-9`
deterministic trace, and check that every ledger closes. The largest
discrepancies were 1.68 standard errors for scalar and 1.23 for Stokes.
Separate 256-seed runs at `1e-9` use a table that favors reflections alone
and a table with randomized scores; both pass well inside 4 standard errors.
Targeted scalar and polarized results match bit for bit with one and four
Rayon threads, apart from wall time. The existing digests were left in place.

J2 can supply its uniforms where the scalar and polarized roulette loops call
`rng.next_f64()`. The guided sampler takes the same uniform as
`roulette_pick` or `roulette_pick_child` and returns the selected index and
its interval width. The pilot has its own seed domain. Keep its table frozen
across the independently scrambled main batches; the new stopping rule in
`trace_to_target` applies automatically to scrambled batches as well.


## 20. Phase J2: randomized quasi-Monte Carlo (Owen-scrambled Sobol), 2026-12-12

**Go/no-go verdict: NO-GO on all three fixtures.** Owen-scrambled Sobol on the
leading roulette decisions (`dims = 8`) reduces median rays to 1 % by only
**1.09×** on the 40-facet array (1,350 vs 1,475 rays) and **1.20×** on the 2-D
facet array (7,803 vs 9,351 rays), and increases rays by 4 % (**0.96×**, 3,275
vs 3,150) on the returning fold — well below the plan's **≥ 1.5×** threshold.
On the 2-D expander, the median measured error under `StopRule::Estimate` also
crept above the 1.0 % request (1.093 %, with 13/24 seeds ≤ 1.1 %). The
implementation is kept strictly opt-in behind `TraceConfig::with_sampling`
(default `Sampling::Pseudo`, leaving every existing digest and test unchanged)
so the coordinator can re-measure on a quiet machine and decide whether to
keep it opt-in or drop it.

### Implementation and decision-dimension rule

- **`src/qmc.rs`** (no new crate dependency): 32-bit Sobol direction numbers
  precomputed at compile time from Joe & Kuo (2008) `new-joe-kuo-6.21201` for
  `MAX_SOBOL_DIMS = 32` dimensions (`DEFAULT_SOBOL_DIMS = 8`), paired with
  hash-based Owen nested uniform scrambling (Laine & Karras 2011; Burley 2020)
  using independent per-dimension 32-bit seeds derived from
  `Rng::stream_seed(scramble_seed, dim)`. Evaluation is index-based and
  stateless, so parallel Rayon traces are bit-identical across thread counts.
- **Configuration:** `Sampling::{Pseudo, ScrambledSobol { dims }}` on
  `TraceConfig` with `TraceConfig::with_sampling` and
  `Sampling::scrambled_sobol()` (default `Sampling::Pseudo`).
- **Rule for look-ahead splits and deterministic branches:** only a genuine
  stochastic roulette hit (`drawable_count >= 2`, at least two positive-energy
  `Worth::Draw` branches) on the input ray's main guided chain consumes a
  Sobol dimension (`dim = 0..dims` at `point_index = ray_index` within the
  batch). Deterministic single-branch hits (`drawable_count <= 1`, e.g. TIR
  bounces or facet crossings where look-ahead settles the other branch) do not
  consume Sobol dimensions. Branches spawned by look-ahead splits
  (`Worth::Split`) and any secondary reflections they produce carry
  `sobol_dim = None` and draw from the per-ray xoshiro256\*\* PRNG stream so
  they never steal or shift dimensions from the main chain. Decisions beyond
  `dims` fall back to the per-ray PRNG stream. Both scalar and polarized
  (Stokes) loops follow this exact rule.
- **Independent batches and J3 pilot:** in `Tracer::trace_to_target` and
  `trace_to_target_polarized`, batch `b` uses scramble seed
  `Rng::stream_seed(base, b)`, keeping `MapSpread` an honest error estimate
  under both `StopRule::Estimate` and `StopRule::Conservative`. The J3 pilot
  stays in its own PRNG seed domain (`Rng::stream_seed(base, u64::MAX)`) and
  keeps its frozen table across scrambled main batches.
- **Stochastic source skipped:** `PupilGrid` and `FieldGrid` store discrete
  sample vectors rather than continuous pupil/field domains, and
  `Tracer::trace_to_target` takes `&[Ray]` (fixed launch composition per batch
  so `MapSpread` measures sampler variance against the fixed-ray `1e-9`
  deterministic reference). Replacing `PupilGrid` with continuous scrambled
  samples would neither fit the existing `SourceGrid` API cleanly nor converge
  to the fixed-ray deterministic reference maps, so it was skipped.

### Go/no-go and calibration measurements (Phase H configuration)

Run `cargo test --release -p taffeta-waveguide --test facet_array --test
roulette_loop sobol_go_no_go_table -- --ignored --nocapture --test-threads=1`.
Measured at `cb03ec9` + Phase J2 edits, `CUTOFF = 1e-4`, `TargetError::default()`
(1 % RMS, 25 rays/batch on 40 facets and returning fold, 9 rays/batch on 2-D
facets, `min_batches = 16`, `max_rays = 100,000`), `1e-9` deterministic
reference, 24 seeds per row, Sobol `dims = 8`. Timings on the shared machine
are indicative.

**Stopped 1 % target (24 seeds):**

| Fixture | Rule | Sequence | Proposal | Rays median [range] | Ray ratio (pseudo/sobol) | Time ms [range] | Met | ≤ 1.0 % | ≤ 1.1 % | Declared med | Measured med [range] |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| 40 facets | estimate | pseudo | aware | 1,475 [1,125–1,950] | — | 22.44 [16.74–28.51] | 24/24 | 18/24 | 20/24 (83.3%) | 0.994% | 0.780% [0.323–2.516%] |
| 40 facets | estimate | sobol8 | aware | 1,350 [975–1,675] | **1.09×** | 20.09 [15.16–25.56] | 24/24 | 13/24 | 16/24 (66.7%) | 0.994% | 0.980% [0.308–1.829%] |
| 40 facets | estimate | pseudo | guided | 1,614 [1,314–2,164] | — | 24.80 [21.28–32.14] | 24/24 | 15/24 | 20/24 (83.3%) | 0.996% | 0.889% [0.349–2.568%] |
| 40 facets | estimate | sobol8 | guided | 1,439 [1,089–1,814] | **1.12×** | 22.30 [18.04–27.24] | 24/24 | 13/24 | 18/24 (75.0%) | 0.994% | 0.943% [0.483–1.913%] |
| 40 facets | conservative | pseudo | aware | 3,725 [3,125–4,725] | — | 54.85 [46.76–69.54] | 24/24 | 20/24 | 21/24 (87.5%) | 0.623% | 0.573% [0.169–1.349%] |
| 40 facets | conservative | sobol8 | aware | 3,525 [2,650–4,250] | **1.06×** | 52.49 [39.50–63.06] | 24/24 | 20/24 | 20/24 (83.3%) | 0.621% | 0.596% [0.278–1.650%] |
| 2-D facets | estimate | pseudo | aware | 9,351 [8,991–9,594] | — | 155.86 [149.89–160.23] | 24/24 | 15/24 | 17/24 (70.8%) | 1.000% | 0.967% [0.377–1.702%] |
| 2-D facets | estimate | sobol8 | aware | 7,803 [7,353–8,352] | **1.20×** | 130.29 [124.81–140.37] | 24/24 | 8/24 | 13/24 (54.2%) | 1.000% | 1.093% [0.477–1.967%] |
| 2-D facets | estimate | pseudo | guided | 9,433 [9,046–9,946] | — | 139.40 [134.97–145.81] | 24/24 | 15/24 | 17/24 (70.8%) | 1.000% | 0.973% [0.539–1.644%] |
| 2-D facets | estimate | sobol8 | guided | 7,912 [7,543–8,398] | **1.19×** | 116.32 [111.52–124.18] | 24/24 | 9/24 | 11/24 (45.8%) | 1.000% | 1.148% [0.421–1.959%] |
| 2-D facets | conservative | pseudo | aware | 21,897 [20,889–22,302] | — | 365.71 [350.55–373.79] | 24/24 | 21/24 | 24/24 (100%) | 0.657% | 0.780% [0.400–1.093%] |
| 2-D facets | conservative | sobol8 | aware | 17,973 [17,478–18,630] | **1.22×** | 301.93 [292.54–310.56] | 24/24 | 14/24 | 20/24 (83.3%) | 0.656% | 0.935% [0.444–1.335%] |
| Returning fold | estimate | pseudo | aware | 3,150 [2,600–4,100] | — | 50.42 [42.29–67.49] | 24/24 | 21/24 | 21/24 (87.5%) | 0.997% | 0.534% [0.177–1.739%] |
| Returning fold | estimate | sobol8 | aware | 3,275 [2,550–3,825] | **0.96×** | 53.42 [41.39–63.35] | 24/24 | 17/24 | 18/24 (75.0%) | 0.997% | 0.758% [0.237–1.979%] |
| Returning fold | estimate | pseudo | guided | 3,539 [3,064–4,664] | — | 55.45 [47.52–71.13] | 24/24 | 21/24 | 21/24 (87.5%) | 0.998% | 0.624% [0.187–2.030%] |
| Returning fold | estimate | sobol8 | guided | 3,639 [2,739–4,139] | **0.97×** | 55.29 [42.92–61.82] | 24/24 | 16/24 | 17/24 (70.8%) | 0.998% | 0.543% [0.135–2.459%] |
| Returning fold | conservative | pseudo | aware | 7,850 [6,750–9,350] | — | 129.26 [109.62–153.32] | 24/24 | 23/24 | 24/24 (100%) | 0.637% | 0.429% [0.109–1.061%] |
| Returning fold | conservative | sobol8 | aware | 7,800 [6,150–8,725] | **1.01×** | 126.23 [100.27–140.85] | 24/24 | 23/24 | 24/24 (100%) | 0.637% | 0.458% [0.155–1.038%] |

**Fixed-batch calibration for scrambled Sobol (24 seeds, no early stop):**

| Fixture | Proposal | Batches | Declared RMS | Measured RMS | Ratio (decl/meas) | Median meas | Max meas |
|---|---|---:|---:|---:|---:|---:|---:|
| 40 facets | aware | 16 | 1.782% | 1.991% | 0.895 | 1.648% | 3.600% |
| 40 facets | aware | 32 | 1.271% | 1.247% | 1.019 | 1.106% | 3.477% |
| 40 facets | aware | 64 | 0.905% | 0.921% | 0.983 | 0.849% | 1.829% |
| 40 facets | guided | 16 | 1.844% | 2.159% | 0.854 | 1.762% | 4.494% |
| 40 facets | guided | 32 | 1.315% | 1.263% | 1.041 | 0.929% | 3.225% |
| 40 facets | guided | 64 | 0.933% | 0.918% | 1.017 | 0.875% | 1.913% |
| 2-D facets | aware | 16 | 7.279% | 7.761% | 0.938 | 6.636% | 16.344% |
| 2-D facets | aware | 32 | 5.233% | 5.669% | 0.923 | 4.898% | 11.145% |
| 2-D facets | aware | 64 | 3.681% | 3.766% | 0.977 | 3.527% | 6.678% |
| 2-D facets | guided | 16 | 7.280% | 7.767% | 0.937 | 6.602% | 16.370% |
| 2-D facets | guided | 32 | 5.242% | 5.715% | 0.917 | 5.204% | 11.303% |
| 2-D facets | guided | 64 | 3.693% | 3.942% | 0.937 | 3.713% | 5.969% |
| Returning fold | aware | 16 | 2.896% | 2.343% | 1.236 | 1.438% | 5.458% |
| Returning fold | aware | 32 | 1.988% | 1.615% | 1.231 | 1.074% | 3.262% |
| Returning fold | aware | 64 | 1.402% | 1.342% | 1.045 | 1.133% | 2.776% |
| Returning fold | guided | 16 | 3.015% | 2.556% | 1.180 | 1.677% | 6.117% |
| Returning fold | guided | 32 | 2.093% | 1.997% | 1.048 | 1.615% | 3.764% |
| Returning fold | guided | 64 | 1.482% | 1.456% | 1.018 | 1.100% | 2.808% |

All declared/measured ratios stay within **0.854–1.236**, matching J3's
calibration band (0.849–1.241), confirming that `MapSpread` over independent
Owen scrambles remains an honest error estimator.

**Variance vs batch size `N` (32 independent scrambles, `EyeboxAware`,
multipliers `1×..16×` of the fixture's bundle):**

| Fixture | Sequence | `1×` RMS | `2×` RMS | `4×` RMS | `8×` RMS | `16×` RMS | Variance slope (`N^β`) | RMS slope (`N^α`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 40 facets (`N = 25..400`) | pseudo | 7.359% | 6.095% | 4.682% | 3.081% | 2.186% | −0.897 | −0.449 |
| 40 facets (`N = 25..400`) | sobol8 | 6.814% | 4.732% | 3.469% | 2.165% | 1.541% | **−1.083** | **−0.542** |
| 2-D facets (`N = 9..144`) | pseudo | 32.064% | 21.202% | 15.466% | 9.779% | 6.721% | −1.125 | −0.562 |
| 2-D facets (`N = 9..144`) | sobol8 | 29.230% | 19.553% | 14.113% | 9.245% | 5.607% | **−1.169** | **−0.585** |
| Returning fold (`N = 25..400`) | pseudo | 11.440% | 8.869% | 7.169% | 4.956% | 3.271% | −0.891 | −0.445 |
| Returning fold (`N = 25..400`) | sobol8 | 12.016% | 8.261% | 6.198% | 4.191% | 3.025% | **−0.992** | **−0.496** |

**Why RQMC does not clear 1.5× here.** Each roulette draw is a discrete step
discontinuity (`u < p`) on a long path of stochastic splits, so the
integrand is neither smooth nor low-dimensional; the convergence rate stays
near `N^(-1/2)` (RMS slopes −0.50 to −0.59, only marginally steeper than
pseudo-random). In addition, `TargetError::default()` traces small,
non-power-of-two batches (`25` or `9` rays per independent scramble) over
distinct pupil points and averages across independent batches (which always
scales as `B^(-1/2)`). At larger single-batch sizes (`N = 400` on 40 facets),
Sobol does reach a 2.0× variance reduction (1.54% vs 2.19% RMS), but at the
default batch sizes needed for adaptive stopping, the gain is only 1.09×–1.20×
and fails the 1.5× go/no-go gate.

### Verification

- `qmc::tests` (5 unit tests): GF(2) primitivity of all 31 Joe–Kuo
  polynomials and initial direction numbers, `[0, 1)` bounds, exact base-2
  stratification for `2^1..2^8` before and after Owen scrambling across all 32
  dimensions, unbiasedness over 512 scrambles for an 8-D integral, and
  cross-scramble independence.
- `tests/facet_array.rs`:
  - `sobol_roulette_is_unbiased_scalar_and_stokes_for_aware_and_guided`
    (256 seeds, 96-ray bundle): scalar 1.63 SE / Stokes 2.19 SE (`EyeboxAware`)
    and scalar 1.63 SE / Stokes 2.21 SE (`Guided`, reweighting asserted), with
    exact ledger closure (`≤ 1e-10`) on every ray.
  - `sobol_roulette_is_thread_count_independent`: bit-identical scalar and
    polarized `trace_to_target` results on 1 vs 4 Rayon threads for both
    `EyeboxAware`/`Estimate` and `Guided`/`Conservative`.
- All existing waveguide tests and digests pass unchanged.


## 21. J2b: the demanding RQMC check, 2026-12-12

J2 (§20) tested Owen-scrambled Sobol only on the waveguide's default target loop
(25- and 9-ray batches at 1 % RMS, discrete branch steps, deep roulette paths).
J2b tests the two regimes where RQMC is actually expected to pay: **high sample
counts** (`N = 2^8 .. 2^16`, powers of two, `R = 32` independent scrambles) and
**smooth, low-dimensional continuous integrands** (continuous stochastic
waveguide sources in 5-D, and sequential geometric MTF in 2-D/3-D/5-D).

All measurements ran in release mode (`--release -- --ignored --nocapture
--test-threads=1`). No production API was added; prototypes live in
`crates/taffeta-waveguide/tests/support/j2b.rs`,
`crates/taffeta-waveguide/tests/facet_array.rs` (`j2b_experiment_a`,
`j2b_exp_a_diag`, `j2b_experiment_b`), and
`crates/taffeta-seq/tests/j2b_mtf_rqmc.rs` (`j2b_experiment_c_geometric_mtf`).
No ratios are extrapolated beyond the measured `N` range; where one baseline
did not reach a target within the measured range, the direct error at the
endpoint `N` is reported instead.

### Summary table and verdicts

| Experiment | Dim | Slope (pseudo vs Sobol) | Rays ratio P/S @ 1 % | Rays ratio P/S @ 0.3 % | Rays ratio P/S @ 0.1 % | Verdict (N range) |
|---|---:|---|---:|---:|---:|---|
| **A.1** 40-facet roulette, fixed-N (`1e-4`, dims 8/16/32) | 8–32 | −0.342 vs −0.322 / −0.262 / −0.228 | 1.49× / 2.17× / **4.05×** | bias floor (~0.50 %) | bias floor (~0.50 %) | **Moderate** at 1 % (2.2–4.1×, N=256–4k); **blocked** below 0.5 % by `1e-4` cutoff bias |
| **A.1** 2-D facet roulette, fixed-N (`1e-4`, cycled `i % 9`) | 8–32 | −0.446 vs −0.283 / −0.292 / −0.288 | **0.26×** (worse; stride-9 alias) | unreachable | unreachable | **None / regression** on cycled batches; **4.0×** (`N=8192`, `1e-6`) when grouped |
| **A.2** Target loop (`batch=512`, `1e-4`, 40-facet / 2-D) | 8 | — (adaptive `B × 512`) | 1.00× / 1.06× | 1.32× / 1.02× (biased) | 1.31× / 1.03× (biased) | **None (< 1.5×)** on existing target loop (N=2k–924k) |
| **B1** 40-facet 5-D source, deterministic (`1e-6`, 3×3 eyebox) | 5 | −0.505 vs **−0.545** | **~31×** (S: 881; P: 3.60 % @ 2k) | S < 0.65 % @ 2k | — | **Large benefit (≥ 3×)** across N=256–2,048 (map ~31×, min/max ~29×, CV ~35×) |
| **B1** 2-D facet 5-D source, deterministic (`1e-6`, 3×3 eyebox) | 5 | −0.466 vs **−0.559** | **3.3–4.3×** (S: 0.43 % vs P: 0.89 % @ 1k) | — | — | **Large benefit (≥ 3×)** across N=256–1,024 (3.3–4.3×) |
| **B2** 40-facet 5-D Sobol source + PRNG roulette (`1e-6`) | 5 (+roulette) | −0.538 vs −0.488 | **5.3–7.6×** (S: 4,168; P: 1.20 % @ 16k) | S: 0.52 % @ 16k | — | **Large benefit (≥ 3×)** across N=256–16,384 (source variance dominates) |
| **B2** 2-D facet 5-D Sobol source + PRNG roulette (`1e-6`) | 5 (+roulette) | −0.457 vs −0.418 | **1.0–1.3×** (CV 1 %: 1.30×) | — | — | **None (< 1.5×)** across N=256–16,384 (roulette variance is 98 % of total) |
| **C** Cooke triplet geom. MTF, 2-D pupil (on / off 10°) | 2 | −0.525 / −0.505 vs **−1.236 / −1.192** | **> 200× / 122×** | S: 801 / 725 (P > 65k) | S: 1,950 / 1,822 (P > 65k) | **Large benefit (≥ 3×)** across N=256–65,536 (100×–890× error reduction) |
| **C** Cooke triplet geom. MTF, 3-D pupil + λ (on / off 10°) | 3 | −0.486 / −0.496 vs **−1.231 / −1.192** | **> 200× / 123×** | S: 818 / 824 (P > 65k) | S: 1,996 / 2,073 (P > 65k) | **Large benefit (≥ 3×)** across N=256–65,536 |
| **C** Cooke triplet geom. MTF, 5-D pupil + λ + field (on / off) | 5 | −0.535 / −0.504 vs **−1.229 / −1.158** | **> 200× / 99.7×** | S: 825 / 1,028 (P > 65k) | S: 2,016 / 2,654 (P > 65k) | **Large benefit (≥ 3×)** across N=256–65,536 |

**Decision in one sentence:** Do **not** invest further in RQMC on waveguide
roulette decisions alone (Experiment A), where discrete branch steps, `1e-4`
cutoff bias, and stride aliasing cap the target-loop gain at 1.0–1.3×; **do**
adopt Owen-scrambled Sobol for **continuous source sampling** (Experiment B:
5–35× fewer rays whenever source variance is material) and for **sequential
geometric MTF** (Experiment C: 100×+ fewer rays than pseudo-random and 3–87×+
fewer than fixed grids).

---

### Experiment A: waveguide roulette at high N

Fixtures: 40-facet 1-D array (25-ray bundle) and 2-D facet array (9-ray
bundle), `CUTOFF = 1e-4`, exact per-ray `1e-9` deterministic reference summed
with the exact batch multiplicity (eliminating composition bias from `N % M`).

#### A.1 Fixed-N sweep (`N = 2^8 .. 2^15`, `R = 32` scrambles, `EyeboxAware`)

| Fixture | Sequence | `256` | `512` | `1,024` | `2,048` | `4,096` | `8,192` | `16,384` | `32,768` | RMS slope |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 40 facets | pseudo | 2.490% | 2.138% | 1.473% | 0.929% | 0.770% | 0.628% | 0.570% | 0.552% | −0.342 |
| 40 facets | sobol8 | 2.241% | 1.663% | 1.225% | 0.798% | 0.690% | 0.638% | 0.499% | 0.493% | −0.322 |
| 40 facets | sobol16 | 1.786% | 1.383% | 1.026% | 0.761% | 0.689% | 0.583% | 0.531% | 0.518% | −0.262 |
| 40 facets | sobol32 | 1.621% | 1.019% | 0.879% | 0.701% | 0.606% | 0.523% | 0.505% | 0.511% | −0.228 |
| 40 facets | guided+sobol8 | 2.312% | 1.625% | 1.229% | 0.801% | 0.682% | 0.630% | 0.505% | 0.480% | −0.327 |
| 2-D facets | pseudo | 5.951% | 4.759% | 3.279% | 2.228% | 1.642% | 1.231% | 0.979% | 0.715% | −0.446 |
| 2-D facets | sobol8 | 6.101% | 3.843% | 3.275% | 2.377% | 2.292% | 2.009% | 1.497% | 1.407% | −0.283 |
| 2-D facets | sobol16 | 6.217% | 4.320% | 3.452% | 2.577% | 2.470% | 2.096% | 1.534% | 1.427% | −0.292 |
| 2-D facets | sobol32 | 6.130% | 4.265% | 3.449% | 2.608% | 2.490% | 2.093% | 1.540% | 1.439% | −0.288 |
| 2-D facets | guided+sobol8 | 6.060% | 3.871% | 3.303% | 2.365% | 2.322% | 1.999% | 1.480% | 1.400% | −0.285 |

Two root causes were uncovered and confirmed directly in `j2b_exp_a_diag`:

1. **A ~0.50 % deterministic cutoff bias floor at `CUTOFF = 1e-4`.** On
   40 facets (launch ray energy `1/25 = 0.04`), `Worth::Split` out-coupling
   branches are pushed deterministically without roulette reweighting, so once
   `guided_energy * R_facet < 1e-4` they are dropped into `out.cutoff`. At
   `N = 16,384` (`R = 16`), `CUTOFF = 1e-4` leaves `meas = 0.563%` vs
   `decl = 0.269%` (`decl/meas = 0.478`, pseudo) and `0.477%` vs `0.152%`
   (`0.318`, sobol32). Lowering `cutoff` to `1e-6` removes the bias completely:
   `pseudo` drops to `0.267%` (`decl/meas = 1.009`) and `sobol32` to `0.165%`
   (`decl/meas = 0.921`, **2.62×** variance reduction), matching `1e-8`
   (`0.268%` / `0.170%`). The same ~0.48 % floor appears on 2-D facets at
   `0.1 %` target.
2. **Stride-9 Sobol aliasing on 2-D facets.** `batch_of` cycles
   `rays[index % rays.len()]`. For `rays.len() = 9` (`64 ≡ 1 mod 9`), each ray
   sees a stride-9 subsequence of the base-2 Sobol sequence, breaking dyadic
   stratification and inflating variance by 3–4× at `N ≥ 4,096` (`sobol8`
   `1.407%` vs `pseudo` `0.715%` at `N = 32,768`). In `j2b_exp_a_diag` at
   `N = 8,192` (`cutoff = 1e-6`, `R = 16`), grouping copies of each ray into
   contiguous blocks flips `sobol8` from **1.929 %** (3.1× worse variance than
   pseudo's `1.101%`) to **0.574 %** (**4.03× better variance** than pseudo's
   `1.151%`); a single repeated ray gives **0.685 %** vs `1.109%` (**2.62×**).

#### A.2 Target loop at tight targets (`batch_rays = 512`, `min_batches = 4`, 16 seeds, caps 4M rays / 120 s)

No ray or time cap bit on any row. Best `dims` from A.1 (`dims = 8` at
`N = 32,768` under `1e-4` bias):

| Fixture | Rule | Target | Sequence | Proposal | Rays med [range] | Ratio P/S | Met | ≤ 1.1× | Decl med | Meas med [range] |
|---|---|---:|---|---|---:|---:|---:|---:|---:|---|
| 40 facets | estimate | 1.0% | pseudo | aware | 2,048 [2,048–3,584] | — | 16/16 | 12/16 | 0.819% | 0.768% [0.313–1.592%] |
| 40 facets | estimate | 1.0% | sobol8 | aware | 2,048 [2,048–2,560] | 1.00× | 16/16 | 12/16 | 0.678% | 0.758% [0.470–1.645%] |
| 40 facets | estimate | 1.0% | sobol8 | guided | 3,072 [3,072–3,584] | 0.67× | 16/16 | 13/16 | 0.637% | 0.731% [0.501–1.568%] |
| 40 facets | estimate | 0.3% | pseudo | aware | 14,848 [5,632–20,480] | — | 16/16 | 6/16 | 0.298% | 0.478% [0.235–1.119%] |
| 40 facets | estimate | 0.3% | sobol8 | aware | 11,264 [5,632–15,360] | 1.32× | 16/16 | 1/16 | 0.297% | 0.533% [0.316–0.851%] |
| 40 facets | estimate | 0.3% | sobol8 | guided | 11,264 [7,168–16,384] | 1.32× | 16/16 | 0/16 | 0.294% | 0.507% [0.376–0.746%] |
| 40 facets | estimate | 0.1% | pseudo | aware | 143,872 [126,464–155,136] | — | 16/16 | 0/16 | 0.100% | 0.505% [0.371–0.624%] |
| 40 facets | estimate | 0.1% | sobol8 | aware | 110,080 [97,792–122,368] | 1.31× | 16/16 | 0/16 | 0.100% | 0.496% [0.376–0.590%] |
| 40 facets | estimate | 0.1% | sobol8 | guided | 98,816 [88,064–109,568] | 1.46× | 16/16 | 0/16 | 0.100% | 0.494% [0.406–0.633%] |
| 40 facets | conservative | 1.0% | pseudo | aware | 6,144 [2,048–9,216] | — | 16/16 | 16/16 | 0.479% | 0.583% [0.301–1.047%] |
| 40 facets | conservative | 1.0% | sobol8 | aware | 2,048 [2,048–7,168] | 3.00×* | 16/16 | 13/16 | 0.550% | 0.671% [0.460–1.645%] |
| 40 facets | conservative | 0.3% | pseudo | aware | 43,008 [35,840–48,128] | — | 16/16 | 5/16 | 0.181% | 0.467% [0.251–0.792%] |
| 40 facets | conservative | 0.3% | sobol8 | aware | 33,280 [23,552–41,984] | 1.29× | 16/16 | 1/16 | 0.179% | 0.470% [0.313–0.703%] |
| 2-D facets | estimate | 1.0% | pseudo | aware | 9,728 [5,120–11,776] | — | 16/16 | 6/16 | 0.982% | 1.279% [0.417–2.316%] |
| 2-D facets | estimate | 1.0% | sobol8 | aware | 9,216 [2,560–11,776] | 1.06× | 16/16 | 10/16 | 0.983% | 1.044% [0.630–2.226%] |
| 2-D facets | estimate | 1.0% | sobol8 | guided | 10,240 [3,584–12,288] | 0.95× | 16/16 | 9/16 | 0.975% | 0.976% [0.421–2.516%] |
| 2-D facets | estimate | 0.3% | pseudo | aware | 100,864 [88,064–116,736] | — | 16/16 | 1/16 | 0.300% | 0.522% [0.286–0.674%] |
| 2-D facets | estimate | 0.3% | sobol8 | aware | 99,328 [89,600–106,496] | 1.02× | 16/16 | 0/16 | 0.300% | 0.519% [0.371–0.767%] |
| 2-D facets | estimate | 0.3% | sobol8 | guided | 101,376 [90,624–107,008] | 1.00× | 16/16 | 1/16 | 0.300% | 0.543% [0.305–0.761%] |
| 2-D facets | estimate | 0.1% | pseudo | aware | 923,648 [907,264–956,928] | — | 16/16 | 0/16 | 0.100% | 0.470% [0.369–0.538%] |
| 2-D facets | estimate | 0.1% | sobol8 | aware | 896,000 [878,080–919,040] | 1.03× | 16/16 | 0/16 | 0.100% | 0.483% [0.382–0.545%] |
| 2-D facets | estimate | 0.1% | sobol8 | guided | 898,048 [871,936–920,576] | 1.03× | 16/16 | 0/16 | 0.100% | 0.486% [0.394–0.541%] |
| 2-D facets | conservative | 1.0% | pseudo | aware | 26,112 [23,040–31,232] | — | 16/16 | 16/16 | 0.587% | 0.586% [0.321–1.004%] |
| 2-D facets | conservative | 1.0% | sobol8 | aware | 25,600 [21,504–30,208] | 1.02× | 16/16 | 15/16 | 0.588% | 0.711% [0.448–1.114%] |
| 2-D facets | conservative | 0.3% | pseudo | aware | 247,296 [229,888–260,608] | — | 16/16 | 0/16 | 0.193% | 0.473% [0.347–0.579%] |
| 2-D facets | conservative | 0.3% | sobol8 | aware | 239,616 [225,792–250,368] | 1.03× | 16/16 | 0/16 | 0.193% | 0.482% [0.384–0.633%] |

\* At `Conservative` 1.0% on 40 facets, `sobol8` frequently met the `1.40 * rms <= 1%`
first-check rule at `min_batches = 4` (2,048 rays), dropping coverage from 16/16
to 13/16; at binding targets (0.3% and 0.1%) the steady-state ratio is **1.29–1.32×**
on 40 facets and **1.02–1.03×** on 2-D facets. Because `MapSpread` averages across
independent 512-ray batches, the per-batch Sobol advantage is fixed at the 512-ray
variance ratio (~1.3× on 40 facets, ~1.03× on 2-D facets) and does not grow with
total rays.

---

### Experiment B: continuous 5-D stochastic source over a 3×3 eyebox

Prototype in `tests/support/j2b.rs`: 5-D continuous source with zero rejection
sampling — `(u0, u1)` via Shirley–Chiu concentric disk mapping onto a `r = 0.45 mm`
entrance pupil on the coupling face, `(u2, u3)` onto a `±3° × ±3°` field cone,
and `u4` onto `λ ∈ [512, 552] nm`. Every ray launches with `energy = 1.0` and
the accumulated `3 × 3` eyebox map is divided by `N`, keeping `energy_cutoff`
scale-invariant across `N`. Reference: `16 × N_max` deterministic Sobol rays
(`32,768` rays on 40 facets, `ref_SE = 0.140%`, `det_cutoff = 1e-6` with
`0.076% < 0.1%` bias vs `1e-8`, 9/9 reported bins; `16,384` rays on 2-D facets,
`ref_SE = 0.087%`, 8/9 reported bins).

#### 40-facet array (9/9 reported bins; ref `min/max = 0.3083`, `CV = 0.3311`)

| Mode | Sequence | `N` | Map RMS | Map `decl/meas` | `min/max` err | `CV` err | `CV decl/meas` |
|---|---|---:|---:|---:|---:|---:|---:|
| B1 det | pseudo | 256 / 1,024 / 2,048 | 10.33% / 5.11% / 3.60% | 0.989 / 0.993 / 0.996 | 15.43% / 8.28% / 5.44% | 10.39% / 4.97% / 3.70% | 1.009 / 1.015 / 1.001 |
| B1 det | **sobol5** | 256 / 1,024 / 2,048 | **2.08% / 0.94% / 0.65%** | **0.994 / 0.990 / 0.991** | **3.34% / 1.16% / 1.02%** | **1.86% / 0.80% / 0.62%** | **0.980 / 0.923 / 0.993** |
| B1 det | grid5 | 256 / 1,024 / 2,048 | 62.72% / 14.18% / 13.50% | — | 100.0% / 9.25% / 9.83% | 110.8% / 12.10% / 11.32% | — |
| B2 roul | pseudo | 256 / 4,096 / 16,384 | 11.44% / 2.66% / 1.20% | 0.990 / 0.972 / 0.976 | 15.82% / 3.46% / 1.74% | 10.36% / 2.41% / 1.33% | 0.987 / 0.960 / 0.960 |
| B2 roul | **sobol5** | 256 / 4,096 / 16,384 | **3.86% / 0.96% / 0.52%** | **1.004 / 0.968 / 0.925** | **4.59% / 0.90% / 0.70%** | **2.43% / 0.63% / 0.41%** | **1.015 / 0.898 / 0.577** |
| B2 roul | grid5 | 256 / 4,096 / 16,384 | 62.72% / 13.58% / 2.67% | 0.044 / 0.068 / 0.155 | 100.0% / 7.88% / 0.69% | 110.6% / 10.59% / 0.47% | 0.003 / 0.080 / 0.438 |

#### 2-D facet array (8/9 reported bins; ref `min/max = 0.0270`, `CV = 1.0046`)

| Mode | Sequence | `N` | Map RMS | Map `decl/meas` | `min/max` err | `CV` err | `CV decl/meas` |
|---|---|---:|---:|---:|---:|---:|---:|
| B1 det | pseudo | 256 / 512 / 1,024 | 1.70% / 1.27% / 0.89% | 0.998 / 1.000 / 0.998 | 3.24% / 1.83% / 1.32% | 0.88% / 0.58% / 0.43% | 1.008 / 1.008 / 1.014 |
| B1 det | **sobol5** | 256 / 512 / 1,024 | **0.93% / 0.62% / 0.43%** | **1.005 / 0.976 / 0.991** | **1.24% / 0.94% / 0.73%** | **0.43% / 0.31% / 0.24%** | **1.012 / 1.016 / 1.009** |
| B1 det | grid5 | 256 / 512 / 1,024 | 3.67% / 1.25% / 1.28% | — | 6.88% / 0.73% / 0.72% | 2.55% / 0.45% / 0.47% | — |
| B2 roul | pseudo | 256 / 4,096 / 16,384 | 11.78% / 3.01% / 1.83% | 0.938 / 0.822 / 0.708 | 51.23% / 15.14% / 10.48% | 4.64% / 1.39% / 0.80% | 1.015 / 0.940 / 0.763 |
| B2 roul | sobol5 | 256 / 4,096 / 16,384 | 10.40% / 3.28% / 1.82% | 0.985 / 0.868 / 0.686 | 42.28% / 18.03% / 10.46% | 5.08% / 1.50% / 0.73% | 1.010 / 0.967 / 0.876 |
| B2 roul | grid5 | 256 / 4,096 / 16,384 | 11.38% / 3.56% / 2.12% | 0.897 / 0.748 / 0.607 | 46.18% / 16.95% / 10.57% | 6.15% / 2.13% / 0.77% | 0.920 / 0.650 / 0.887 |

**Why B1 and B2 behave as they do:**
- In **B1 (deterministic)**, the integrand is smooth inside each eyebox bin and
  discontinuous only at bin/facet edges, so Sobol's slope is slightly steeper
  than Monte Carlo (`−0.545` to `−0.559` vs `−0.466` to `−0.505`), while the
  5-D stratification cuts the variance constant by **25–35× on 40 facets** and
  **3.3–4.3× on 2-D facets**.
- In **B2 (roulette)**, total variance is `Var_source + Var_roulette`. On
  40 facets, `Var_source` is ~90 % of total variance, so Sobol on the 5-D
  source cuts total rays by **5.3–7.6×** (1 % map RMS in 4,168 rays vs >16,384
  for pseudo; 1 % CV in 1,798 rays). On 2-D facets, `Var_roulette` (choosing
  one turn facet out of 16 per ray) is 98 % of total variance, so stratifying
  only the source yields 1.0–1.3×.
- **RQMC vs fixed 5-D tensor grid:** A 5-D tensor grid of `N = 256..8,192` rays
  places only 2–8 nodes per axis, creating severe discretization bias
  (13.5–14.7 % on 40 facets; 1.28 % on 2-D facets B1). Worse, in B2,
  `MapSpread` over a fixed grid only sees roulette noise (`decl/meas = 0.04–0.17`
  on 40 facets), so the grid reports a tiny error bar while being wrong by 14 %.
  Scrambled Sobol has both **5–21× lower error** and an **honest error bar**
  (`decl/meas = 0.93–1.01`).

---

### Experiment C: sequential geometric MTF on the Cooke triplet

Test: `crates/taffeta-seq/tests/j2b_mtf_rqmc.rs` on the unvignetted Cooke
triplet (`tutorial` prescription with `dispersive_catalogue()`, EPD 10 mm,
d-line 587.6 nm), evaluating `MTF(f) = |E[exp(i 2π f · Δx)]|` along sagittal
and tangential axes at `f ∈ [5, 10, 15, 25]` cycles/mm (useful passband,
valid entries `ref ≥ 0.05`: 6/8 on-axis, 7/8 at 10° off-axis). Variants:
**2-D** concentric pupil, **3-D** pupil + F–C band `[486.1, 656.3] nm`, and
**5-D** pupil + λ + `±0.5° × ±0.5°` field patch (centered on each ray's
field-dependent chief ray). Reference: `16 × 2^17 = 2^21` Sobol rays (32× max
`N`; reference SE `0.00014–0.00017 %`).

| Field & dim | Method | `256` | `1,024` | `4,096` | `16,384` | `65,536` | Slope | Rays @ 1 % | Rays @ 0.3 % | Rays @ 0.1 % | `decl/meas` range |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| On-axis 2-D | pseudo | 21.53% | 8.36% | 4.39% | 2.05% | 1.010% | −0.525 | > 65,536 | > 65,536 | > 65,536 | — |
| On-axis 2-D | **sobol** | **1.09%** | **0.177%** | **0.042%** | **0.0075%** | **0.00114%** | **−1.236** | **302** | **801** | **1,950** | **0.963–1.012** |
| On-axis 2-D | grid | 3.32% | 0.793% | 0.196% | 0.0489% | 0.01224% | −1.010 | 967 (3.2×) | 3,184 (4.0×) | 9,445 (4.8×) | — |
| On-axis 3-D | pseudo | 16.76% | 8.66% | 5.03% | 2.12% | 1.167% | −0.486 | > 65,536 | > 65,536 | > 65,536 | — |
| On-axis 3-D | **sobol** | **1.12%** | **0.181%** | **0.045%** | **0.0078%** | **0.00116%** | **−1.231** | **308** | **818** | **1,996** | **0.955–1.014** |
| On-axis 3-D | grid | 13.67% | 9.86% | 3.23% | 0.759% | 0.553% | −0.648 | 21,155 (68.8×) | > 65,536 | > 65,536 | — |
| On-axis 5-D | pseudo | 20.13% | 8.35% | 4.79% | 2.24% | 0.864% | −0.535 | > 65,536 | > 65,536 | > 65,536 | — |
| On-axis 5-D | **sobol** | **1.12%** | **0.183%** | **0.046%** | **0.0078%** | **0.00119%** | **−1.229** | **310** | **825** | **2,016** | **0.962–1.013** |
| On-axis 5-D | grid | 37.78% | 37.73% | 13.74% | 13.97% | 9.89% | −0.268 | > 65,536 | > 65,536 | > 65,536 | — |
| Off-axis 2-D | pseudo | 11.73% | 5.22% | 3.14% | 1.27% | 0.652% | −0.505 | 32,116 | > 65,536 | > 65,536 | — |
| Off-axis 2-D | **sobol** | **1.18%** | **0.169%** | **0.036%** | **0.0061%** | **0.00138%** | **−1.192** | **264 (122×)** | **725** | **1,822** | **0.978–1.015** |
| Off-axis 2-D | grid | 5.69% | 1.137% | 0.271% | 0.0669% | 0.01671% | −1.036 | 1,156 (4.4×) | 3,693 (5.1×) | 10,661 (5.9×) | — |
| Off-axis 3-D | pseudo | 11.42% | 5.60% | 3.39% | 1.48% | 0.716% | −0.496 | 36,869 | > 65,536 | > 65,536 | — |
| Off-axis 3-D | **sobol** | **1.22%** | **0.215%** | **0.042%** | **0.0073%** | **0.00153%** | **−1.192** | **300 (123×)** | **824** | **2,073** | **0.983–1.015** |
| Off-axis 3-D | grid | 31.05% | 9.54% | 5.55% | 1.131% | 0.483% | −0.766 | 26,143 (87.1×) | > 65,536 | > 65,536 | — |
| Off-axis 5-D | pseudo | 11.37% | 6.06% | 3.14% | 1.44% | 0.711% | −0.504 | 36,227 | > 65,536 | > 65,536 | — |
| Off-axis 5-D | **sobol** | **1.47%** | **0.279%** | **0.054%** | **0.0149%** | **0.00187%** | **−1.158** | **363 (99.7×)** | **1,028** | **2,654** | **0.984–1.016** |
| Off-axis 5-D | grid | 25.45% | 25.32% | 30.53% | 30.33% | 9.38% | −0.078 | > 65,536 | > 65,536 | > 65,536 | — |

Direct nearest-`N` checks confirm every interpolated ray count: e.g. off-axis
5-D at 1 % predicts `pseudo = 36,227` (direct `N = 32,768` gives `1.075%`) and
`sobol = 363` (direct `N = 256` gives `1.473%`, `N = 512` gives `0.666%`).
Even in 2-D, Owen-scrambled Sobol beats the equal-`N` concentric tensor grid by
**3.2–5.9×** (slope `−1.19` to `−1.24` vs `−1.01` to `−1.04`) while providing an
exact error bar (`decl/meas = 0.955–1.016`); in 3-D it beats the grid by
**69–87×**, and in 5-D the tensor grid is unusable (9–30 % error at 65,536 rays
vs 0.0019 % for Sobol).

---

### Calibration summary for Owen-scrambled Sobol

Across all unbiased regimes, independent Owen scrambles yield honest error bars:
- **Experiment A (unbiased `cutoff = 1e-6`):** `decl/meas = 0.921` on 40 facets
  (`N = 16,384`); at `cutoff = 1e-4`, `decl/meas` drops to `0.24–0.47` at high
  `N` solely because `MapSpread` measures variance around the biased `1e-4`
  mean rather than the `1e-9` reference.
- **Experiment B1 (deterministic 5-D source):** `decl/meas = 0.976–1.005` on map
  RMS and `0.909–1.016` on `CV` across both fixtures and all `N`.
- **Experiment B2 (5-D Sobol source + roulette, 40 facets):** `decl/meas =
  0.925–1.005` on map RMS across `N = 256..16,384`.
- **Experiment C (2-D/3-D/5-D geometric MTF):** `decl/meas = 0.955–1.016` across
  all 6 variants and all 9 values of `N` (`256..65,536`).

---

### What a production version would need (scope & crate placement)

1. **Shared Owen-scrambled Sobol primitive (`taffeta-core`, ~150 LOC):** move
   `qmc.rs` (currently in `taffeta-waveguide`) plus `concentric_disk` into
   `taffeta-core::qmc` so both `taffeta-waveguide` and `taffeta-seq` share one
   tested implementation with zero code duplication.
2. **Stochastic source API for Experiment B (`taffeta-waveguide`, ~250–350 LOC):**
   - Add a `ContinuousSource` (or `SourceDomain` / `StochasticSource` sibling to
     `SourceGrid` in `src/source.rs`) describing continuous pupil disk/rect,
     field cone/rect, and spectral band/CDF, with deterministic power-of-two
     `sample_sobol(n, scramble_seed)` and `sample_pseudo(n, seed)` methods
     emitting unit-energy rays (with `1/N` scaling applied at accumulation so
     `energy_cutoff` stays scale-invariant).
   - Add `Tracer::trace_source_to_target(&source, &eyebox, &target)` in
     `src/trace.rs`, drawing a fresh independent Owen scramble of `batch_rays`
     (power of two) per batch into `MapSpread`, so `StopRule::{Estimate,
     Conservative}` works out of the box on continuous sources.
   - Expose in `taffeta-py` if Python users need it (+~80 LOC).
3. **RQMC geometric MTF analysis for Experiment C (`taffeta-seq`, ~200–300 LOC):**
   - Add `Mtf::geometric_rqmc` (or a `GeometricMtfConfig` with frequencies,
     optional wavelength band/weights, optional field patch, `samples_per_batch`
     power of two, and `scrambles` / target error) in `src/analysis/mtf.rs`.
   - Evaluate `|E[exp(i 2π f · Δx)]|` directly without spot-histogram binning
     error, returning both the MTF curves and per-frequency standard errors from
     independent Owen scrambles. Uses `trace_bundle` / `PacketProgram` on the
     monochromatic 2-D path and parallel scalar trace on polychromatic 3-D/5-D.

---

### Honest caveats

- **Aperture edges and vignetting.** Experiment C used the unvignetted Cooke
  triplet (`aperture = None`, matching `tests/psf_mtf.rs::tutorial`). Real
  vignetting or hard aperture stops introduce step discontinuities in the pupil
  integrand, which will degrade Sobol's convergence slope from `~N^(-1.2)`
  toward `~N^(-0.75)` (still substantially steeper than Monte Carlo's
  `N^(-0.5)`, and still vastly better than a 3-D/5-D tensor grid, as B1's
  hard-edged eyebox bins already demonstrate).
- **Nonlinear uniformity figures (`min/max` vs `CV`).** Both `min/max` and `CV`
  are nonlinear functions of the bin map. When any reported bin is dim (as on
  2-D facets where `min/max = 0.027`), `min/max` amplifies relative noise by
  10× compared to `CV` (`10.5%` vs `0.73%` at `N = 16,384`), and nonlinear
  Jensen bias can cause the scramble spread of `CV` to under-report true error
  once the error approaches the reference floor (`cv_decl/meas = 0.577` at
  `N = 16,384` on 40-facet B2). Error bars on nonlinear figures should be
  computed by jackknife/bootstrap over scrambles or by converging the linear
  bin map first.
- **Cutoff bias at tight targets.** `TraceConfig::energy_cutoff = 1e-4` is fine
  for 1 % studies, but introduces a ~0.50 % bias floor on 40-facet and 2-D
  facet arrays against a `1e-9` reference (and on 2-D facets, even `1e-6`
  deterministic still carries 1.10 % bias vs `1e-8`). Any study targeting
  `≤ 0.3 %` must lower `energy_cutoff` accordingly (e.g. `1e-6` on 40 facets,
  `≤ 1e-8` on 2-D facets), because `MapSpread` measures variance, not cutoff
  bias.
- **No roulette benefit when roulette dominates.** On 2-D facets under
  roulette (B2), turn-facet branch variance is 98 % of total variance, so RQMC
  on the source alone does not help; reducing variance there still requires
  splitting at the turn array rather than QMC sampling.
