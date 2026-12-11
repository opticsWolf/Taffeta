# taffeta-waveguide — side walls, 2-D grading, sub-bin eyebox

Second milestone for the waveguide engine. All edits are inside
`crates/taffeta-waveguide/` (`src`, `tests`, `docs`); nothing in
`taffeta-core`, `taffeta-seq`, `taffeta-coatings`, `taffeta-materials`,
`taffeta-io`, the root `Cargo.toml` or `Cargo.lock` was touched. No dependency
was added.

Verification on this machine:

```
cargo test -p taffeta-waveguide            → 91 passed, 0 failed (50 lib + 41 integration)
cargo clippy -p taffeta-waveguide --all-targets → 0 warnings from this crate
cargo test --workspace                     → taffeta-waveguide green; taffeta-coatings
                                             --lib red from a concurrent worker's edit
```

Milestone 1's numbers still hold unchanged: the out-coupled series
`0.3 / 0.21 / 0.147 / 0.1029`, `delivered = 0.7599`, the graded flat map and the
roulette agreement all come out bit for bit as before, and the throughput of
the expansion fixture is unchanged (§4).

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
```

`lib.rs` re-exports `Edge`, `EdgeWalls`, `WallBehaviour`, `Table2D`,
`SeparableProfile` and `SubBin` alongside the existing names.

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

## 3. Tests added (33 new, 91 total)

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

### Unit tests (15 new inside `src/`)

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
  every extra surface visible. `BroadPhase` is still the seam with no
  implementation.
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
