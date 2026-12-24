# F11: wide BVH by entry distance, and the tube-map raster

2026-12-24. AMD Ryzen 9 5950X, 32 threads, Windows 11, `rustc` 1.100.1, release
build for the default x86-64 target. Baseline: `0f2eb95b`.

## B4. Wide BVH walked by entry distance: go

`WideBvh<N>` (`crates/taffeta-waveguide/src/wide.rs`) tests `N` boxes at a node
and always follows the nearest one first. It needs no extra crate and no
architecture-specific code. With four boxes it is the default search since
2026-12-24, by the owner's decision. `Bvh` stays available:

```rust
scene.set_broad_phase(Box::new(Bvh::new(scene.surfaces())));
```

The condition was: no loss on the 43-surface cascade, and the gain above about
250 surfaces kept. Both hold. Speed against `Bvh`, three full runs of
`obvhs_bench`, each value the median of 7 traces:

| Scene | Surfaces | 4 wide, 32 threads | 8 wide, 32 threads | 4 wide, 1 thread | 8 wide, 1 thread |
|---|---|---|---|---|---|
| slab 50 | 56 | 1.03–1.11× | 1.09–1.10× | 1.57–1.58× | 1.60–1.65× |
| slab 250 | 256 | 1.12–1.21× | 1.13–1.16× | 1.66–1.72× | 1.70–1.77× |
| slab 500 | 506 | 1.27–1.31× | 1.25–1.33× | 1.68–1.75× | 1.78–1.81× |
| slab 1000 | 1 006 | 1.30–1.37× | 1.31–1.36× | 1.79–1.82× | 1.81–1.84× |
| slab 2500 | 2 506 | 1.35–1.40× | 1.32–1.38× | 1.76–1.80× | 1.86–1.93× |
| slab 5000 | 5 006 | 1.36–1.44× | 1.38–1.56× | — | — |
| slab 10000 | 10 006 | 1.24–1.44× | 1.35–1.47× | — | — |
| cascade 40 | 43 | 0.94, 1.02, 1.26× | 1.01–1.13× | 1.18–1.20× | 1.11–1.17× |

- The cascade on 32 threads is noisy: its trace takes under a millisecond, and
  `Bvh` itself varied by 23 % between the runs. One thread is the clearer
  reading, and there it gains every time.
- `obvhs` in the same program is 0.33–0.34× on the cascade with 32 threads and
  0.14–0.15× with one. Its loss was the visiting order, as its report supposed.
- With `target-cpu=x86-64-v3` the picture is the same (one run: 1.03× on the
  cascade, 1.09–1.33× on the slabs with 32 threads).
- Memory is 70–103 bytes a surface for four children, 70–232 for eight, 136–152
  for `Bvh` and 77 for `obvhs`. Four is the default for that reason; the speeds
  are level.
- The build is about four times slower than `Bvh`'s, because it weighs every
  split: 1.6 ms for 1 000 surfaces, 10–12 ms for 5 000.

The answers are the linear scan's, bit for bit: the tree prunes with unrounded
`f64` boxes and the same slab test as `Bvh`. `tests/broad_phase.rs` checks
nodes of three, four and eight on every fixture, with ties and four values of
`t_min`; `tests/obvhs.rs` does so on generated slabs up to 2 500 facets.

### Small scenes, and the default

`broad_phase.rs::crossover_between_the_scan_and_the_hierarchy`, three runs each:

| Scene | Surfaces | `WideBvh` / scan, 32 threads | `WideBvh` / `Bvh`, 32 threads | `WideBvh` / scan, 1 thread | `WideBvh` / `Bvh`, 1 thread |
|---|---|---|---|---|---|
| Fresnel slab | 2 | 0.91–0.93× | 0.99–1.04× | 0.93× | 0.98–0.99× |
| Expansion plate | 3 | 0.94–0.99× | 1.05–1.10× | 1.04–1.05× | 1.08–1.09× |
| Cascade, 1 mirror | 4 | 0.98–1.02× | 1.00–1.03× | 1.31–1.33× | 1.15× |
| Cascade, 2 mirrors | 5 | 1.01–1.02× | 1.00–1.03× | 1.46–1.48× | 1.13–1.14× |
| Cascade, 3 mirrors | 6 | 1.05–1.09× | 1.05–1.06× | 1.69–1.70× | 1.30× |
| Rimmed plate | 7 | 1.27–1.31× | 1.18–1.23× | 1.65–1.70× | 1.23–1.25× |
| Cascade, 7 mirrors | 10 | 1.41–1.49× | 1.02–1.07× | 2.47–2.49× | 1.10–1.11× |
| Cascade, 18 mirrors | 21 | 3.13–3.26× | 1.09–1.14× | 4.95–5.02× | 1.18–1.20× |
| Cascade, 40 mirrors | 43 | 6.65–7.18× | 1.15–1.24× | — | — |
| Cascade, 60 mirrors | 63 | 10.6–11.1× | 1.25–1.31× | 14.0× | 1.29–1.30× |

These traces are longer than those of `obvhs_bench` and keep the best of 30, so
they also settle the noisy cascade row above: 1.15–1.24× over `Bvh`.

- Where a tree is used at all, `WideBvh` was never behind `Bvh` by more than 1 %
  (0.99× once, at 8 surfaces).
- `DEFAULT_MIN_SURFACES` goes from 7 to 6, the smallest scene on which the tree
  won every run. Smaller scenes keep the scan.
- The build takes 13 µs for the cascade and 10–12 ms for 5 000 surfaces. A scene
  builds its tree once, at its first query.

## B5. Tube-map raster: target met, narrowly

The condition was a single-threaded cost under 10 % of the trace with the maps
unchanged to round-off. 10 267 rays, 64 × 64 cells, slow singlet; medians of 301
estimates, old and new in turn, three rounds:

| | Old | New |
|---|---|---|
| Plain map, 1 thread | 0.741–0.756 ms, 10.3–10.8 % | 0.676–0.693 ms, **9.4–9.5 %** |
| With uncertainty, 1 thread | 3.12–3.25 ms, 44.5–45.6 % | 2.74–2.76 ms, 37.4–38.3 % |
| Plain map, 32 threads | 0.52–0.57 ms, 7.5–8.2 % | 0.54–0.57 ms, 7.5–7.8 % |

- The starting point was already 10.6 %, not the 15.6 % on record. That earlier
  drop is not from this change.
- The uncertainty map was 47.0 % of the trace on one thread on record (25.4 % is
  its figure for 32 threads). It is 45 % before this change and 38 % after, so the
  10 % target is met for the plain map only.
- Fusing the raster with the vertex fit, as planned, would not have helped the
  plain map: it does no fit. The cost was setup. Most tubes are smaller than a
  cell, and each paid four library calls to round its box to cells.
- Now each vertex is rounded once, a tube that holds no cell centre is dropped
  after a few integer comparisons, and the edge setup has no branches. The two
  copies of the drawing loop are one.
- With several threads the per-vertex table cost more than it saved, so it is
  built only when a single thread does the work. The map is the same either way.
- The vertex fit sums fifteen moments instead of a full matrix and eliminates
  without swapping rows.

72 maps (four focus positions, three ray counts, six grids) were compared with
the old code. Irradiance and the energy totals are bit-identical in all of them.
The summed uncertainty differs by at most 5.4e-11, relative.
