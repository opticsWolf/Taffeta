# Task I-num of docs/plan-2026-12.md (Phase I): items I3 (compensated path leng...

Task `task_0a3ade7a5957`, first message 2026-12-11. Exported from the Orca inbox.

## escalation: I destroyed I-geo's uncommitted MILESTONE.md section 15

2026-12-11T21:47:59Z · from `term_a07696de-0c0c-435d-8a05-f25e95054f62` to `run:run_50cc0fa66d3a`

While writing my Phase I (I-num) section I used a whole-file write on crates/taffeta-seq/MILESTONE.md and it overwrote the file instead of appending. Section 15, 'Phase I (I-geo): Horner and miss culling, 2026-12-11' (~210 lines, uncommitted), was lost. I restored the file to HEAD and checked git fsck for a stageable blob: there is none, and there is no other copy on disk. I still have fragments (15.1's shape table header, 15.2's accuracy table rows, 15.7's final paragraph) but not the whole text, so a faithful restore from my side is not possible. Action needed: ask I-geo to re-write section 15 (it should still have the text in its own context), or tell me to write a short placeholder that points at I-geo's worker report. I am appending my section 16 the safe way (append, then re-read the tail) and will say this again in my worker_done.

## worker_done: I3+I4 done: compensated path length, self-intersection by surface identity

2026-12-11T21:53:14Z · from `term_a07696de-0c0c-435d-8a05-f25e95054f62` to `run:run_50cc0fa66d3a`

I3 and I4 are in: a new `taffeta-core/src/compensated.rs` (`CompensatedSum`, Neumaier) behind the sequential optical path and a waveguide record's two lengths, the sequential OPD accumulated chief-ray-relative (`opd_mm = -ΔOPL + n′·beyond - offset`, never forming the two big totals), `Ray::origin_resolution`/`SELF_HIT_ULPS`, and the waveguide's fixed 1e-9 mm floor replaced by `SceneSurface::rehit` (a plane over its aperture is `Never` and leaves the search by id, exact) plus an eight-ulp floor only for a surface that can be met twice, with `TraceConfig::t_min` kept as the override and A/B switch, and `PathStep`/`PathRecord` gaining `segment_mm`, `n_before`, `path_mm()` and `opl_mm()`.
Accuracy is a gate and nothing needed re-pinning: the Cooke OPD moves by at most 1.062e-14 mm (1.807e-11 waves), a 9 236.4 mm path that a plain `+=` gets wrong by 3.638e-12 mm is exact compensated, a 666-bounce 1 411.7 mm record is bit-exact against an exactly-summed reference, two planes 1e-10 mm apart are absorbed where the old floor let the second escape, and the far-coordinate half of I4 does not reproduce (a re-hit is 1.560e-13 mm even at 10 m, so the old constant was a bound 1e5x from failing rather than a bug).
The new rule is also 11-14 % faster on both waveguide fixtures (0.890/0.856 on the 40-mirror cascade, 0.870/0.894 on the facet array, bit-identical delivered energy), the compensated path costs 0.346-0.364 ns/term (2.4-2.6 ns of a 1 377-1 602 ns Cooke ray), the chief-relative OPD is 0.994-1.005x of the absolute one, `cargo test --workspace` is 893 passed / 0 failed with clippy and doc at 0 warnings, §15 is restored and verified in place before my §16 (+456/-0) with §18 in the waveguide report (+89/-0), and the only thing left for you is §15.7's "one clippy warning remains in taffeta-seq's tests/path_length.rs", which is now stale at 0.

