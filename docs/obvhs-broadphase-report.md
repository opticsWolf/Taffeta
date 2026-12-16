# `obvhs` behind `BroadPhase`: does an eight-wide BVH beat ours?

Date: 2026-12-16
Branch: `opticsWolf/obvhs-broadphase`
Crate: `taffeta-waveguide` (`src/cwbvh.rs`, `src/bvh.rs`, `src/scene.rs`)
Answer: **keep it as an option, do not adopt it as the default.** On a slab with a
few hundred to ten thousand facets the wide tree is 1.1–1.4× faster than `Bvh`;
on the crate's own 40-mirror cascade it is **3× slower**, and it hands the trace
the same hits, bit for bit, at the price of a new dependency and an `f32` tree.

Machine: AMD Ryzen 9 5950X (16 cores / 32 threads), 32 GB, Windows 11,
`rustc 1.100.0`, release build, default `target-cpu`, 32 rayon threads. The
timings below are from two full runs on an idle machine (load 9–26 %).

## 1 What was built

- `obvhs` 0.4.0 as an **optional** dependency of `taffeta-waveguide`, behind the
  cargo feature `obvhs` (`default = []`). `cargo tree -p taffeta-waveguide` does
  not contain it without the feature, so the default build, the default search
  and the public API outside the feature are unchanged.
- `src/cwbvh.rs` — `ObvhsBroadPhase`, a `BroadPhase` over `obvhs`'s eight-wide
  compressed BVH (CWBVH, PLOC/SAH build plus reinsertion optimisation, `f32`
  boxes, SSE traversal), built from **the same `surface_bounds` boxes** `Bvh` uses.
  Two recipes: `with_min_surfaces` indexes every box, `with_span_split` also
  applies the crate's own rule for boxes that span the scene.
- `examples/obvhs_bench/` — the synthetic slab generator, the 40-mirror cascade
  reference, and the harness that produced every number here. `tests/obvhs.rs`
  pulls the generator in by path, so the equivalence test and the benchmark run on
  the same scenes.
- `tests/broad_phase.rs` — the crate's existing equivalence tests, extended under
  the feature to hold the wide tree (both recipes) to the same bit-exact standard
  as `Bvh`: same surface, same `t`, same tie, same ledger, at `t_min` of −5, 0,
  1e-9 and 2 mm.

### Licence

`obvhs` 0.4.0 is `MIT OR Apache-2.0` (`LICENSE-MIT` and `LICENSE-APACHE` ship in
the crate), which is MPL-2.0-compatible and is now recorded in `NOTICE.md`.
Nothing to stop here.

### Why the answers are still bit-identical

The tree only decides *which* surfaces are worth asking; `consider` and
`nearest_in` do the rest on the same `f64` ray, so the only way it can be wrong is
by leaving out a surface the ray meets. Four guards, all in `src/cwbvh.rs`:

1. every box handed to `obvhs` is grown by `2e-6` of the scene's largest
   coordinate (about 0.6 µm on a 300 mm slab), some sixteen times `f32`'s own
   resolution there, so the round trip through `f32` and the eight-bit node
   compression (which rounds outward) cannot pull a face inside its surface;
2. `obvhs` clamps every node entry at its own `1e-4` floor, so the ray is handed
   over shifted *back* along itself by at least that much — and further when the
   caller asks for hits behind its origin, which is what makes `t_min = -5 mm`
   work;
3. the walk is cut short against the best hit in hand with the parameter loosened
   by `1e-5` relative and `1e-4` absolute, so no tie is pruned by a rounding
   error; a tie that survives is resolved by `consider`, i.e. to the lower id;
4. a ray the `f32` tree cannot be trusted with — non-finite coordinates, or a
   direction component in the band below `1e-6` where `obvhs` substitutes a
   reciprocal — and a search reaching more than 10 m behind its origin go to the
   reference scan.

`candidates` enumerates the half-line (a ray is a half-line); `nearest_avoiding`
is exact at any `t_min`.

## 2 What was measured

Scenes:

- **slab *N*** — a 4 mm glass slab with two mirrored faces, four rim walls (one a
  detector) and *N* small tilted mirror facets (2.4 × 1.8 mm, on a 3 mm pitch,
  ± 25° tilts, fixed seed), so the facet density and size stay put and only the
  surface count changes. The slab grows with *N*: 24 × 21 mm at 50 facets,
  300 × 300 mm at 10 000. Rays are launched inside it on a ± 55° fan, so each one
  walks the slab until it reaches a wall.
- **cascade 40** — the 40-mirror partial-mirror cascade of `tests/broad_phase.rs`
  (43 surfaces in all), with 1024 rays straight up +z, the crate's own scene size.

Protocol: `TraceConfig::deterministic()`, fixed seed, one ray count per scene
(2048 down to 192 as the scene grows, so every cell takes a comparable time), 7
repetitions per cell, **median**, four searches interleaved and rotated inside each
repetition so a drifting machine charges the drift to all of them. A trace is only
counted when every search booked a bit-identical ledger for every ray — the numbers
would be worthless otherwise. The linear scan was measured at **every** size: the
slowest, 10 006 surfaces × 192 rays, takes 0.24 s, so nothing is skipped or
estimated here.

A second full run agreed with each ratio below to within 0.08× (worst: 1.27
against 1.35 on slab 10 000); the tables quote the second run.

## 3 Throughput — full trace, rays per second

| scene | surfaces | rays | hops/ray | linear | bvh | obvhs | obvhs-wide | obvhs / bvh | obvhs-wide / bvh | bvh / linear |
|---|---|---|---|---|---|---|---|---|---|---|
| slab 50 | 56 | 2048 | 6.2 | 838 k | 1 716 k | 1 766 k | 1 744 k | 1.03× | 1.02× | 2.05× |
| slab 100 | 106 | 2048 | 8.2 | 384 k | 1 774 k | 1 815 k | 1 780 k | 1.02× | 1.00× | 4.62× |
| slab 250 | 256 | 1024 | 12.1 | 115 k | 1 303 k | 1 494 k | 1 550 k | 1.15× | 1.19× | 11.3× |
| slab 500 | 506 | 768 | 15.3 | 46.3 k | 1 036 k | 1 312 k | 1 265 k | **1.27×** | 1.22× | 22.4× |
| slab 1000 | 1006 | 512 | 22.4 | 15.6 k | 818 k | 981 k | 926 k | 1.20× | 1.13× | 52.6× |
| slab 2500 | 2506 | 384 | 30.8 | 4 472 | 585 k | 727 k | 683 k | 1.24× | 1.17× | 131× |
| slab 5000 | 5006 | 256 | 40.2 | 1 614 | 353 k | 492 k | 452 k | **1.39×** | 1.28× | 219× |
| slab 10000 | 10006 | 192 | 43.4 | 789 | 331 k | 422 k | 391 k | 1.27× | 1.18× | 420× |
| cascade 40 | 43 | 1024 | 9.7 | 471 k | 1 607 k | 492 k | 495 k | **0.31×** | 0.31× | 3.41× |

Nanoseconds per interaction, the same rows: our tree 55–70 ns on the slabs except
93 ns at 56 surfaces, the wide tree 45–55 ns except 67 ns at 106 and 91 ns at 56,
and on the cascade **64 ns against 210 ns**.

What it says:

- Against the reference scan the wide tree is a runaway win, as ours is: 2× at 56
  surfaces, 11× at 256, 420× at 10 006. Neither tree is in question as a *kind* of
  solution; the question is only which tree.
- Against **our** tree the wide one wins by 10–39 % above ~250 surfaces, is level
  below ~100, and loses by a factor of **3.2 on the cascade**.
- The span split (our `wide` list, folded into the wide tree) changes nothing
  beyond the run-to-run spread: 1.19× against 1.15× at 256 surfaces, 1.13× against
  1.20× at 1006. It is not the remedy, and it is not the cause of the cascade loss
  (0.31× with and without).

## 4 The tree on its own

One `candidates` call per ray over the launch bundle — no intersection, no trace:
the tree and nothing else.

| scene | surfaces | linear candidates | bvh candidates | obvhs candidates | obvhs-wide candidates | bvh query | obvhs query | obvhs-wide query | obvhs-wide / bvh |
|---|---|---|---|---|---|---|---|---|---|
| slab 50 | 56 | 56 | 6.7 | 1.9 | 6.7 | 140 ns | 102 ns | 85 ns | 0.61× |
| slab 250 | 256 | 256 | 6.9 | 2.0 | 6.9 | 187 ns | 116 ns | 120 ns | 0.64× |
| slab 1000 | 1006 | 1006 | 7.1 | 2.1 | 7.1 | 250 ns | 142 ns | 151 ns | 0.61× |
| slab 5000 | 5006 | 5006 | 7.2 | 2.2 | 7.2 | 318 ns | 179 ns | 186 ns | 0.59× |
| slab 10000 | 10006 | 10006 | 7.1 | 2.1 | 7.1 | 312 ns | 169 ns | 176 ns | 0.56× |
| cascade 40 | 43 | 43 | 9.0 | 9.0 | 9.0 | 96 ns | 108 ns | 87 ns | 0.91× |

- The wide tree is **the better tree**: the same query costs 36–44 % less than ours
  and hands over 70 % fewer surfaces (2.0 against 7.0) on every slab. Its boxes
  are tighter and it answers eight children at once.
- On the cascade it hands over exactly the same surfaces as ours and costs 12 %
  more — 43 surfaces, a tree two or three levels deep, where the per-node cost of
  the wide layout is all that is left.
- The span split gives the wide tree our candidate count back (6.9–7.2) at nearly
  the same query time: the surfaces it takes out of the tree are cheap to test as
  slabs, so it neither helps nor hurts.

## 5 Build

Both trees pay the same `surface_bounds` pass first (33 × 33 sag and gradient
samples per surface, ~11 µs per surface), which is 40× the tree build at small
sizes and is why the totals are close.

| scene | surfaces | boxes | bvh total | obvhs total |
|---|---|---|---|---|
| slab 50 | 56 | 597 µs | 602 µs | 622 µs |
| slab 250 | 256 | 2 770 µs | 2 835 µs | 2 812 µs |
| slab 1000 | 1006 | 11.0 ms | 11.4 ms | 11.4 ms |
| slab 5000 | 5006 | 56.7 ms | 58.4 ms | 57.3 ms |
| slab 10000 | 10006 | 121 ms | 128 ms | 112 ms |
| cascade 40 | 43 | 473 µs | 468 µs | 488 µs |

Subtracting the shared pass is noisy at this scale (the box pass is measured
separately, and it drifted 108–121 ms at 10 006 surfaces between the two runs), but
the tree part is: our median split 5–7 ms at 10 006 surfaces, `obvhs`'s PLOC +
reinsertion build ~4 ms in the calmer run, and a few microseconds either way below
a thousand surfaces. **Build time is not a differentiator at these sizes** — a
scene is built once and traced thousands of times — and both are dwarfed by the
box pass.

## 6 Memory

| scene | surfaces | bvh nodes | bvh bytes | bvh B/surface | obvhs nodes | obvhs bytes | obvhs B/surface | obvhs / bvh |
|---|---|---|---|---|---|---|---|---|
| slab 50 | 56 | 63 | 8 264 | 148 | 6 | 4 288 | 77 | 0.52× |
| slab 250 | 256 | 255 | 34 888 | 136 | 31 | 19 888 | 78 | 0.57× |
| slab 1000 | 1006 | 1 023 | 138 184 | 137 | 116 | 77 688 | 77 | 0.56× |
| slab 5000 | 5006 | 5 903 | 745 544 | 149 | 599 | 388 328 | 78 | 0.52× |
| slab 10000 | 10006 | 11 807 | 1 490 632 | 149 | 1 184 | 775 128 | 77 | 0.52× |

The wide tree holds **about half the memory**: 77 bytes per surface against 136–149.
Almost all of the difference is the node array — a CWBVH node is 80 bytes and
holds ~8.5 surfaces (1 184 nodes for 10 006), where our binary tree needs one
72-byte node per surface (11 807). The per-surface tables are the same in both
(56 bytes for the cached box, 8 for the leaf order, 32 per surface kept out of the
tree). At the crate's own sizes — tens of surfaces — both are a rounding error
against a scene's surfaces, so this only matters if a scene reaches thousands.

## 7 Why the cascade loses

The interesting part, because it is the crate's own scene shape: 43 surfaces, most
of them small mirrors, a ray that meets one of them every few millimetres.

- Our walk is ordered **front to back by entry distance** and stops as soon as
  nothing left can beat the hit in hand. The CWBVH walk orders children by
  **octant**, not by distance, so it stops later and tests more nodes before the
  cut-off bites.
- One wide node test is far more work than one binary node test (eight children,
  six quantised bytes each, `f32`, compiled for plain SSE2 here). It pays for
  itself when the tree is deep — which is why the wide tree wins above ~250
  surfaces and why its *unpruned* enumeration is already 40 % cheaper than ours —
  and it does not pay at all on a two-level tree.
- A temporary counter (not committed) on the pruned walks says the same thing from
  the other side: per interaction, our tree tests 3.6–4.1 surfaces on every scene;
  the wide tree offers its callback 3.3–3.8 on the slabs but only **0.76** on the
  cascade. It is not doing more intersections there, it is paying per node: 210 ns
  per interaction against our 64.

So the wide tree's weakness on the crate's scenes is *not* the spanning box that
`Bvh` keeps out of its tree — the span split changes nothing — it is the flat
cost of the wide traversal on a shallow tree.

## 8 The crossover

- **`obvhs` against `Bvh`.** Level (1.00–1.10×) at 56 and 106 surfaces, clearly
  ahead from 256 surfaces (1.10–1.15×) and 1.2–1.4× from 500 up. The crossover is
  about **200–250 surfaces**, and the ceiling is ~1.3×.
- **Either tree against `LinearScan`.** Our own crossover is documented at 7
  surfaces (`bvh.rs`, `DEFAULT_MIN_SURFACES`) and holds here: 2× at 56 surfaces,
  11× at 256, 52× at 1 000, 420× at 10 000. Nothing in this experiment argues for
  moving it.
- **Scene shape matters more than size.** At 43 surfaces the wide tree is 3.2×
  slower; at 56 it is level. A threshold in `N` alone would put the cascade on the
  wrong side of a rule that was meant to help.

## 9 Recommendation

**Keep it as an option; do not adopt it as the default, and do not put it behind a
size threshold.**

For:

- it is 1.2–1.3× faster than `Bvh` above a few hundred surfaces, on a scene family
  (many small facets) this crate builds whole libraries of, and it never loses on
  that family;
- its tree is genuinely better — 40 % cheaper per query and 70 % fewer candidates;
- it holds half the memory;
- its build time is comparable;
- the parity machinery is small and tested bit-for-bit against the reference scan,
  so switching a scene to it cannot change an answer.

Against:

- it is **3× slower on the crate's own 40-mirror cascade**, which is the size and
  shape of the scenes this crate actually traces today (3–45 surfaces). It would
  have to be selected per scene shape, not per scene size, and that is a heuristic
  nobody has a measurement for yet;
- 1.2–1.3× is not worth a new dependency, an `f32` tree, and four
  correctness-preserving guards when the broad phase is not the bottleneck: at
  1 006 surfaces a whole interaction costs 55–63 ns, of which the tree is ~20 ns.
  The profile says the intersections and the tracer, not the search;
- its win is entirely in the tree; nothing else in the crate gets faster.

Where it would change: if a real design lands on the bench — a large facet array,
a millimetre-pitch grating model, a volume with thousands of surfaces — and a
profile puts `Bvh` at the top, then `ObvhsBroadPhase` is already there, behind a
feature flag, at ~1.3×. Two things to measure then, in this order:

1. **`target-cpu=x86-64-v3`** (AVX2/FMA). Everything here is a plain SSE2 build.
   `obvhs`'s traversal is hand-written SIMD, our walk is scalar, so the wide tree's
   share of this win is likely to grow — `docs/plan-2026-12.md` §I1 measured the
   whole trace 5–22 % faster with PGO and a v3 target, and the split between the
   two is not known.
2. **A hybrid**: the wide tree for candidates, our distance ordering for the
   cut-off. The cascade's loss is an ordering loss (§7), and the slab's win is a
   breadth loss; a walk that takes the wide node test and pops its children by
   entry distance would have both. That is a change to `obvhs`, or a walk written
   against its node array, and it is the one experiment here worth a second day.

The feature stays off, the default search stays `Bvh`, and
`examples/obvhs_bench` stays as the harness to re-measure with:
`cargo run --release -p taffeta-waveguide --features obvhs --example obvhs_bench`
(then `-- 50 1000` for one size, or `memory` for the footprint table alone).

## 10 What is committed

- `crates/taffeta-waveguide/src/cwbvh.rs` — `ObvhsBroadPhase` (feature `obvhs`).
- `crates/taffeta-waveguide/src/bvh.rs` — `Reciprocal`, `Aabb::entry`, `Wide`,
  `spans_the_scene` and `typical_length` are now `pub(crate)` so the experiment
  reuses them instead of copying them. No behaviour change.
- `crates/taffeta-waveguide/examples/obvhs_bench/` — the generator and the harness.
- `crates/taffeta-waveguide/tests/obvhs.rs`, and the `obvhs` blocks in
  `tests/broad_phase.rs`.
- `Cargo.toml`, `crates/taffeta-waveguide/Cargo.toml`, `Cargo.lock`, `NOTICE.md`.

Gates: `cargo fmt --all --check`; `cargo clippy --workspace --all-targets -- -D
warnings` with and without `--features taffeta-waveguide/obvhs`; `cargo test
--workspace` with and without the feature; `RUSTDOCFLAGS=-D warnings cargo doc
--no-deps` with and without the feature; `cargo check -p taffeta-py`. All clean.
