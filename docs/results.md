# Taffeta: results, benchmarks and rejected paths

A reference for every number this project has pinned, measured or failed to
reach, from the first commit on 2026-12-10 to `11f7ac2` on 2026-12-14.

## 1. How to read this document

Three kinds of number appear here, and they are never mixed in one column.

- **Reference**: a value the test suite asserts. Change it and a test fails.
  These are listed with the test that holds them (`path::test_name`) and the
  tolerance the test uses, which is often much looser than the accuracy the
  code actually reaches.
- **Benchmark**: a wall-clock or throughput measurement. Never an assertion,
  except where a test deliberately puts a generous bound on a cost ratio (I1
  found two of those sitting on the edge and J0 gave one a stated tolerance).
  Benchmarks belong to a machine, a build and a date.
- **Rejected / missed**: what was tried and did not win, or what was targeted
  and not reached, with the measured number that decided it.

Targets are always labelled as such. A plan target is what the plan asked for
before the work; a measured value is what the code did.

### The machine

| Property | Value |
|---|---|
| CPU | AMD Ryzen 9 5950X, 16 cores / 32 logical processors |
| OS | Windows 10.0.26300.9974 |
| Compiler | rustc 1.100.0 (0ef1bc386 2026-11-09), cargo 1.100.0 |
| Build for every timing in this document | `cargo test --release`, the default release profile |
| Threads | rayon over rays/pupil bundles; the count stated per row where it matters |

The default `[profile.release]` in `Cargo.toml` is untouched: no LTO, no
`codegen-units` override, no `target-cpu`. That is deliberate — the Phase I
review kept it so that phase-to-phase numbers stay comparable, and the faster
variants (`x86-64-v3`, PGO) live in `scripts/pgo-v3.sh` and are reported beside
the default ones, never instead of them.

Two caveats the sources themselves raise, and which this document keeps:

- Many of the 2026-12-11 and 2026-12-12 numbers were taken while several Orca
  workers shared the machine. Where a worker said so, the range is wider and
  the number is marked *shared machine*. The coordinator's review numbers
  (three release runs plus eight runs of each polarized ratio, on a quiet
  machine) are the ones used for verdicts.
- Ratios move with the session even when the code does not. Seq
  polarized/scalar read 1.40x in the Phase G session and 1.46x in the Phase H
  one; the interleaved A/B against `e63f13f` showed no change at all. Where two
  sessions disagree the A/B wins, and the disagreement is recorded in §7.

### Measurement protocol

From the plan's bench protocol (`docs/plan-2026-12.md`, "Bench protocol"):
release builds, at least three complete runs, median quoted with its range,
runs disagreeing by more than 10 % mean a loaded machine and are rerun, A/B
numbers are interleaved inside one run and never compared across sessions, and
every new speed claim gets an `#[ignore]`d cost test that prints one grep-able
line.

### Sources, and how much of this document comes from each

| Source type | What it contributed | Rows citing it (§2 and §5) |
|---|---|---|
| Commit messages on `main` (93 commits, bodies included) | verdicts, headline ratios, corrections; every row carries the commit it belongs to | 404 |
| Worker reports, `results-data/worker-reports/*.md` (104 files, 245 kB) | full bench tables, profiles, follow-up rounds, reviewer corrections | 73 |
| `docs/plan-2026-12.md` (targets, review tables, no-go records) | targets, met/missed verdicts, corrected targets | 82 |
| Test assertions, `crates/*/tests/*.rs` and `#[cfg(test)]` modules | reference values and their tolerances | 201 |
| Crate reports on `main` (`docs/l4-differentials-report.md`, `docs/l5-kde-report.md`, `docs/hero-wavelengths-report.md`, `docs/colour-eyebox-report.md`, `docs/m1c-reweighting-report.md`, `docs/roof-pentaprism-report.md`, `viewer/taffeta-viewer/colour-report.md`) and the older ones inside the crates (`MILESTONE.md`, `milestone-2-report.md`, `step-4b-*`) | quoted where a worker or the plan points at a section, and the L4/L5 tables in §5.15 and §5.16, the hero/colour tables in §5.18 and §5.19, the M1c table in §5.20, the roof table in §5.21 and the viewer captures in §5.22; counted by a `report §n` citation | 55 |
| Measured 2026-12-13 by me: two ignored benches, four pin test files, the whole suite | fresh M1 and M1b timings, confirmation that the pins still pass | 7 rows, plus the suite count in §6 |

§2 and §5 hold 722 content rows; a row can cite more than one source, which is
why the column sums past that. A row counts for a source when it names it — a
commit by its hash, a report by its link or, for a crate report, a `report §n`
citation, a test as `path::test_name`, the plan by the word — so the numbers can
be checked against the file; they were recounted for this revision by exactly
that rule. The worker reports are the richest
source; the plan review tables are the authority where the two disagree, because
they were re-measured on a quiet machine. The counts in the table and the
722-row figure are the 2026-12-14 revision's snapshot; the 2026-12-20 amendment
adds rows in §5.23–§5.29 and leaves the raw-data files unchanged (§8).

### Layout

§2 is a chronological timeline with the decision taken at each step. §3 is the
impact graph: which change moved which metric. §4 is the solution paths: for
each problem, the alternatives that were tried and why the winner won. §5 is
the per-subsystem reference material, three tables each, closing with a
"which method when" table (§5.29) and the merged 0.2.0 Wave 3 results
(§5.30–§5.33). §6 lists the targets still open. §7 collects
the contradictions between sources and the sources that could not be read. §8
indexes the raw data. §9 records this document's own changes.

## 2. Timeline

Each row is one unit of work: what was attempted, the measured result, the
decision, and where it is recorded. Dates are commit dates. Reports are linked
by relative path under `results-data/worker-reports/`.

### 2026-12-10 — the ports

| # | What was attempted | Measured result | Decision | Commit | Report |
|---|---|---|---|---|---|
| 1 | Workspace, with OpticsLab, tpt-optics and Optiland vendored as read-only source material | 5 crates, `navette` for coatings | accepted | `a5fa55a`, `046e7d3` | — |
| 2 | Core geometry: conic roots, Newton for aspheres/freeforms, frames, coordinate breaks | 513 tests in core at the end of the day | accepted | `68f8cb5`, `ba87040`, `30295e3` | [`2026-12-10_task-port-the-asphere-freeform-geometries-into-taffeta-core-_81e55c.md`](results-data/worker-reports/2026-12-10_task-port-the-asphere-freeform-geometries-into-taffeta-core-_81e55c.md) |
| 3 | Materials on navette rather than a second dispersion library | Sellmeier/Cauchy/Herzberger/Conrady + AGF and refractiveindex.info loaders | accepted | `0496f85` | [`2026-12-10_collect-code-materials_0785a8.md`](results-data/worker-reports/2026-12-10_collect-code-materials_0785a8.md) |
| 4 | Coatings: navette-backed TMM solver, quarter-wave AR, Bragg, partial mirror | MgF2 quarter-wave on n = 1.52: R = 1.260079 %; 10-pair TiO2/SiO2 Bragg R = 0.9998069; navette against the tpt-ported reference TMM within 6e-16 at 0/30/60° | accepted | `03219e8` | [`2026-12-10_task-build-taffeta-coatings-the-navette-backed-implementatio_0ea7c4.md`](results-data/worker-reports/2026-12-10_task-build-taffeta-coatings-the-navette-backed-implementatio_0ea7c4.md) |
| 5 | Sequential tracer, first milestone | Cooke EFL 50.001378 mm, Double Gauss 100.207237 / 61.420024 mm, paraxial-vs-real 5.6e-12 relative, on-axis Cooke spot RMS 0.010743470 mm | accepted, with two gaps (below) | `18ae835` | [`2026-12-10_task-taffeta-seq-sequential-ray-tracer-first-milestone_9b5527.md`](results-data/worker-reports/2026-12-10_task-taffeta-seq-sequential-ray-tracer-first-milestone_9b5527.md) |
| 6 | Waveguide engine, first milestone | in-coupler series 0.3 / 0.21 / 0.147 / 0.1029, delivered 0.7599 = 1−0.7⁴, ledger < 1e-12, TIR pipe exit at (20.5, 0, 0.125) mm to 1e-9, ~1.8 M rays/s on 32 cores | accepted; linear scan only, no BVH yet | `18ae835` | [`2026-12-10_task-taffeta-waveguide-branching-waveguide-engine-first-mile_f77a50.md`](results-data/worker-reports/2026-12-10_task-taffeta-waveguide-branching-waveguide-engine-first-mile_f77a50.md) |
| 7 | Coating LUT (phase-aware, per-cell gates) and the Jones module | lookup 100 ns against 11.1 µs exact (111x); table error 2.5e-5–9.2e-5 at a 1e-4 target | accepted; near-critical *phase* left open | `9e8af25` | [`2026-12-10_task-coating-amplitude-lut-jones-matrices-step-4-part-1_e68fae.md`](results-data/worker-reports/2026-12-10_task-coating-amplitude-lut-jones-matrices-step-4-part-1_e68fae.md) |

Gaps recorded on day one, both later closed:

- The Optiland Cooke tutorial's published 0.03120 mm spot was not reproduced
  (the ported prescription's guessed 6 mm semi-diameters clipped a beam that
  fills its own stop). Root cause found on 2026-12-11: the launcher placed the
  entrance pupil at the first vertex when the stop had no clear aperture
  (`d0fc83c`).
- SK16/N-SF5/S-LAM3/S-BAH11 fits were missing from `taffeta-materials`, so the
  tests carried their own datasheet fits. Closed by the preset glasses task
  (`fbc194` in its report).

### 2026-12-11 — Phases A to I, and the viewer

| # | What was attempted | Measured result | Decision | Commit | Report |
|---|---|---|---|---|---|
| 8 | W9 polarization on folded paths | folded readout equal to the unfolded twin to 1e-12; seq polarized/scalar 1.63x | accepted | `26ce57d` | [`2026-12-11_task-w9-of-docs-plan-2026-12-md-polarization-on-folded-paths_1d5a92.md`](results-data/worker-reports/2026-12-11_task-w9-of-docs-plan-2026-12-md-polarization-on-folded-paths_1d5a92.md) |
| 9 | W10 `DGRATING` import | 18 of 18 `.zmx` fixtures import; grating equation to 1e-12 | accepted | `26ce57d` | [`2026-12-11_task-w10-of-docs-plan-2026-12-md-import-zemax-dgrating-surfa_f80d02.md`](results-data/worker-reports/2026-12-11_task-w10-of-docs-plan-2026-12-md-import-zemax-dgrating-surfa_f80d02.md) |
| 10 | W11 waveguide loops without allocation | expansion 1.72 → 2.36 M rays/s, Fresnel slab 2.67 → 3.32 M, polarized/scalar 2.8x → 1.71x; cascade walls +2.1 % (target ≤ 5 %) | accepted except the walls claim | `26ce57d` | [`2026-12-11_task-w11-of-docs-plan-2026-12-md-waveguide-polarized-speed-c_ab11d9.md`](results-data/worker-reports/2026-12-11_task-w11-of-docs-plan-2026-12-md-waveguide-polarized-speed-c_ab11d9.md) |
| 11 | W12 coating LUT lookup speed | 153.4 → 105.7 ns (target ≤ 130 met, stretch ≤ 100 missed by 2 %); grazing cell error 2.02e-2 → 1.26e-3 | accepted | `26ce57d` | [`2026-12-11_task-w12-of-docs-plan-2026-12-md-coating-lut-lookup-speed-an_16dd48.md`](results-data/worker-reports/2026-12-11_task-w12-of-docs-plan-2026-12-md-coating-lut-lookup-speed-an_16dd48.md) |
| 12 | Phase B review: three full release runs | 12 targets: 9 met, 1 exceeded twice, 2 missed (cascade walls, LUT grazing cell) | Phase C set from the misses | `26ce57d` (`9211369` records the baseline) | plan §"Scorecard" |
| 13 | C1 walls off the BVH, threshold 7, eyebox look-ahead | walls cost −2.2 % median (target ≤ 5 % met), full rim +54…+60 % → +12.5 % per ray | accepted | `4b848a5` | [`2026-12-11_task-c1-of-docs-plan-2026-12-md-phase-c-waveguide-walls-in-t_ccdfbb.md`](results-data/worker-reports/2026-12-11_task-c1-of-docs-plan-2026-12-md-phase-c-waveguide-walls-in-t_ccdfbb.md) |
| 14 | C2 Fresnel split once per hit | waveguide 1.72x → 1.37x, seq 1.58x → 1.43x; scalar unmoved | accepted; one ledger digest word re-pinned with a reason | `4b848a5` | [`2026-12-11_task-c2-of-docs-plan-2026-12-md-phase-c-the-core-physics-hot_ee35a5.md`](results-data/worker-reports/2026-12-11_task-c2-of-docs-plan-2026-12-md-phase-c-the-core-physics-hot_ee35a5.md) |
| 15 | C3 aiming, telecentric launch, elliptical apertures | 70°/80° converge through multi-start (8e-10 mm); slopes 1e-17; 5 280 footprint points inside | accepted | `4b848a5` | [`2026-12-11_task-c3-of-docs-plan-2026-12-md-phase-c-sequential-robustnes_f2b812.md`](results-data/worker-reports/2026-12-11_task-c3-of-docs-plan-2026-12-md-phase-c-sequential-robustnes_f2b812.md) |
| 16 | C4 Seidel sums and a 37-term Zernike fit, against Optiland 0.6.3 | per-surface Seidel to 2e-5, on-axis Zernike to 3.8e-4, chromatic 2e-2; 127-ray analysis 0.37 ms, 721-ray 2.0–2.1 ms (missed) | accepted, three OPD defects escalated | `4b848a5` | [`2026-12-11_task-c4-of-docs-plan-2026-12-md-phase-c-seidel-sums-and-a-ze_0eff5c.md`](results-data/worker-reports/2026-12-11_task-c4-of-docs-plan-2026-12-md-phase-c-seidel-sums-and-a-ze_0eff5c.md) |
| 17 | C4 follow-up: OPD sign, launch-direction tilt, exit-pupil sphere | OPD RMS 1.483047 / 1.836861 waves against Optiland 1.483616 / 1.834063; the 396-wave spurious tilt gone; 721-ray 2.089 → 1.763 ms | accepted | `4b848a5` | [`2026-12-11_c4-follow-up-fix-opd-rs-sign-off-axis-tilt-fallback-and-opd-_2f2825.md`](results-data/worker-reports/2026-12-11_c4-follow-up-fix-opd-rs-sign-off-axis-tilt-fallback-and-opd-_2f2825.md) |
| 18 | E1 core intersect/interact: inlining, a branch buffer, a transparent-index door | seq trace 1.739 → 1.133 µs/ray (−35 %), 721-ray analysis 1.705 → 1.257 ms, bit-exact | accepted; 1 ms and ≤ 1.4x missed | `86e7533` | [`2026-12-11_task-e1-of-docs-plan-2026-12-md-phase-e-make-core-intersecti_7dec67.md`](results-data/worker-reports/2026-12-11_task-e1-of-docs-plan-2026-12-md-phase-e-make-core-intersecti_7dec67.md) |
| 19 | E2 roulette on a deep plate, polarized look-ahead | eyebox-aware 0.028× the plain draw's time at equal error; polarized ledger defect fixed (`kind_at`, Σ 94.81 → 60.04) | accepted | `86e7533` | [`2026-12-11_task-e2-of-docs-plan-2026-12-md-phase-e-prove-the-roulette-i_4d052f.md`](results-data/worker-reports/2026-12-11_task-e2-of-docs-plan-2026-12-md-phase-e-prove-the-roulette-i_4d052f.md) |
| 20 | E3 geometric and diffraction PSF/MTF against Optiland | FFT MTF 1.9e-3, geometric 1.6e-3, Strehl 3.7e-3 relative; 7.2–7.4 ms (≤ 5 ms missed) | accepted | `86e7533` | [`2026-12-11_task-e3-of-docs-plan-2026-12-md-phase-e-psf-and-mtf-analyses_024132.md`](results-data/worker-reports/2026-12-11_task-e3-of-docs-plan-2026-12-md-phase-e-psf-and-mtf-analyses_024132.md) |
| 21 | D Python wheel (0.1.0) | 38 pytest, `mypy --strict` clean, 0.98–1.02× Rust | accepted; nothing published | `86e7533` | [`2026-12-11_task-d-of-docs-plan-2026-12-md-a-thin-python-layer-pyo3-matu_5309f2.md`](results-data/worker-reports/2026-12-11_task-d-of-docs-plan-2026-12-md-a-thin-python-layer-pyo3-matu_5309f2.md) |
| 22 | F1 the polarization accumulation | 146 → 76 ns/surface; seq 1.86x → 1.42x, waveguide 1.60x → 1.38x; `lto = "fat"` + `codegen-units = 1` measured | accepted; LTO not adopted | `d0c490d` | [`2026-12-11_task-f1-of-docs-plan-2026-12-md-phase-f-make-the-polarizatio_e3a639.md`](results-data/worker-reports/2026-12-11_task-f1-of-docs-plan-2026-12-md-phase-f-make-the-polarizatio_e3a639.md) |
| 23 | F2 analysis speed | 721-ray Seidel+OPD+Zernike 1.21 → 0.456 ms, diffraction MTF 7.2 → 4.03 ms, pupil trace 5.04 → 1.5 ms | accepted | `d0c490d` | [`2026-12-11_task-f2-of-docs-plan-2026-12-md-phase-f-make-the-sequential-_67bdab.md`](results-data/worker-reports/2026-12-11_task-f2-of-docs-plan-2026-12-md-phase-f-make-the-sequential-_67bdab.md) |
| 24 | F3 a 2-D expander where roulette should win | deterministic 4.6× *faster*; eyebox-aware vs plain draw 1/78 at equal error | accepted as a negative result | `d0c490d` | [`2026-12-11_task-f3-of-docs-plan-2026-12-md-phase-f-show-roulette-sampli_6e9745.md`](results-data/worker-reports/2026-12-11_task-f3-of-docs-plan-2026-12-md-phase-f-show-roulette-sampli_6e9745.md) |
| 25 | F4 Python 0.2.0 | 6 items bound, 61 pytest, overhead 0.87–0.95× | accepted | `d0c490d` | [`2026-12-11_task-f4-of-docs-plan-2026-12-md-phase-f-python-bindings-v0-2_b96dec.md`](results-data/worker-reports/2026-12-11_task-f4-of-docs-plan-2026-12-md-phase-f-python-bindings-v0-2_b96dec.md) |
| 26 | Review fix: a non-transverse `ŝ` on conical diffraction orders | one input state lost 60 % on the expansion plate; `turning_pair` fixes both tracers; four tests added | defect fixed, digests re-pinned with reasons | `d0c490d` | plan §"Phase F review" |
| 27 | G1 polarization invariants everywhere | 12 fixtures × 3 invariants, 0 violations; fails when `turning_pair` is neutered | accepted | `e63f13f` | [`2026-12-11_task-g1-of-docs-plan-2026-12-md-phase-g-polarization-invaria_469e79.md`](results-data/worker-reports/2026-12-11_task-g1-of-docs-plan-2026-12-md-phase-g-polarization-invaria_469e79.md) |
| 28 | G2 a plate whose tree the cutoff cannot close | tree 1 795 / 7 295 / 117 455 / 1 992 417 / 3 219 974 branches per ray at 1e-4…1e-10; eyebox-aware 52.3 ms against deterministic 73.7 ms (1.4×, target 10× missed) | accepted as the first fixture where the draw wins | `e63f13f` | [`2026-12-11_task-g2-of-docs-plan-2026-12-md-phase-g-find-the-regime-wher_7e6471.md`](results-data/worker-reports/2026-12-11_task-g2-of-docs-plan-2026-12-md-phase-g-find-the-regime-wher_7e6471.md) |
| 29 | G3 Python release readiness (abi3 wheels, sdist, examples, changelog) | Linux x86_64/aarch64, macOS universal2, Windows; actionlint clean | accepted; nothing published | `e63f13f` | [`2026-12-11_task-g3-of-docs-plan-2026-12-md-phase-g-get-the-python-packa_86f9f3.md`](results-data/worker-reports/2026-12-11_task-g3-of-docs-plan-2026-12-md-phase-g-get-the-python-packa_86f9f3.md) |
| 30 | H1 one coating answer per hit | 1 per hit in both tracers; navette uncached polarized/scalar 2x → 1.05x; Cooke ratio unchanged (1.46x) | accepted, with the seq target missed and explained | `d1f754b` | [`2026-12-11_task-h1-of-docs-plan-2026-12-md-phase-h-one-coating-answer-p_ce61f6.md`](results-data/worker-reports/2026-12-11_task-h1-of-docs-plan-2026-12-md-phase-h-one-coating-answer-p_ce61f6.md) |
| 31 | H2 the facet-array waveguide | 1.5 mm, n = 1.75, 532 nm, 40 facets at 26.57°, one SiO₂ film graded 20–50 nm; R 1.9–10.8 % out-coupling, 0.4–1.8 % ghost; tree 794 / 6 660 / 102 681 / 924 471 at 1e-4…1e-10 | accepted; the 10x target missed | `d1f754b` | [`2026-12-11_task-h2-of-docs-plan-2026-12-md-phase-h-the-reflective-facet_be2e53.md`](results-data/worker-reports/2026-12-11_task-h2-of-docs-plan-2026-12-md-phase-h-the-reflective-facet_be2e53.md) |
| 32 | H2b trace to a target error | estimator calibrated (declared/empirical 1.01–1.13); 1 % on 40 facets costs 1 400 rays, 56 batches, 26.1 ms, measured 0.549 % | accepted, and it withdraws H2's "2.8×" | `d1f754b` | [`2026-12-11_h2b-trace-to-a-target-error_c6e5b0.md`](results-data/worker-reports/2026-12-11_h2b-trace-to-a-target-error_c6e5b0.md) |
| 33 | H3 Python for the facet array | bound; 77 pytest | accepted | `d1f754b` | [`2026-12-11_task-h3-of-docs-plan-2026-12-md-phase-h-python-bindings-for-_ad3711.md`](results-data/worker-reports/2026-12-11_task-h3-of-docs-plan-2026-12-md-phase-h-python-bindings-for-_ad3711.md) |
| 34 | Viewer V0–V5, then out of the engine workspace | gpui-kit + wgpu viewer for elements, assemblies, ray fans and recorded waveguide paths | accepted, moved to `viewer/` so its dependencies never enter the engine build | `b4cbaca`…`97e29f3`, `e5a5943`, `9622248` | [`2026-12-11_taffeta-viewer-v0-v4_f5c305.md`](results-data/worker-reports/2026-12-11_taffeta-viewer-v0-v4_f5c305.md) |
| 35 | I2 Horner sags and gradients, mul_add only with FMA | within 2 ULP, no digest moved; Forbes departure 5.0× (138 ns) | accepted | `6c41af4` | [`2026-12-11_task-i-geo-of-docs-plan-2026-12-md-phase-i-items-i2-horner-f_e19612.md`](results-data/worker-reports/2026-12-11_task-i-geo-of-docs-plan-2026-12-md-phase-i-items-i2-horner-f_e19612.md) |
| 36 | I5 conservative sag-slab miss cull | 0 false negatives in ~510 000 trials; saves 7–51 % of Newton calls over the shape's domain, and 72–74 % (freeform) / 95–99 % (stray rays) in the aperture-clipped waveguide search | accepted, split per caller by the owner | `6c41af4` | same report |
| 37 | I3 compensated path length, I4 self-intersection by identity | Neumaier OPL; eight-ULP origin floor closes the 1e-10 mm thin-gap failure; waveguide traces 11–14 % faster | accepted | `6c41af4` | [`2026-12-11_task-i-num-of-docs-plan-2026-12-md-phase-i-items-i3-compensa_7a5957.md`](results-data/worker-reports/2026-12-11_task-i-num-of-docs-plan-2026-12-md-phase-i-items-i3-compensa_7a5957.md) |
| 38 | I1 build settings: `codegen-units = 1`, `x86-64-v3`, PGO | `codegen-units = 1` rejected (−13 % on seq); v3 +3–14 % on the waveguide, neutral elsewhere; PGO +5–22 %; PGO+v3 +18–34 % waveguide/facet | default profile kept; `scripts/pgo-v3.sh` added | `64f41cc`, `1fc8ce5` | no worker report; plan §"Phase I review (I1)" and the table in §5.7 |

The H2 facet-array numbers in row 31 were measured on the swapped-media launch;
the regenerated film grade, reflectance, ledger and tree values are in §5.25.

### 2026-12-12 — Phases J and K, and the two experiments

| # | What was attempted | Measured result | Decision | Commit | Report |
|---|---|---|---|---|---|
| 39 | J0 give the cull cost assertion a stated tolerance | 10 % allowance when the cull and the solver's early exit are level | accepted | `02954a7` | plan §J0 |
| 40 | J1a the packet sequential kernel | Cooke bundle 3.22–3.26× (5.47× under PGO+v3), MTF pupil 2.52–2.59×, analyses 2.36–2.53×, Forbes refusal 1.00×; per-ray 1e-12 gate | accepted; `wide::f64x4` beat plain `[f64; 4]` by 1.28× | `77a6c82` | [`2026-12-12_taffeta-phase-j1a-the-packet-sequential-kernel_a82c6b.md`](results-data/worker-reports/2026-12-12_taffeta-phase-j1a-the-packet-sequential-kernel_a82c6b.md) |
| 41 | J1b the polarized packet | 10.5 ms on the Cooke, 1.30× the scalar packet, 0.22× the scalar polarized tracer | accepted; ≤ 1.35× stays open | `e69c51f` | [`2026-12-12_phase-j1b-the-polarized-packet_f539b3.md`](results-data/worker-reports/2026-12-12_phase-j1b-the-polarized-packet_f539b3.md) |
| 42 | J1b follow-up: fair Fresnel comparison | packet polarized / packet scalar 1.73× (default) and 1.46× (PGO+v3) with the same lane Fresnel path; 16-pair scalar A/B +0.7 % | target remains open | `e69c51f` | [`2026-12-12_j1b-review-fair-ratio-polarized-a-b-regression_29cc97.md`](results-data/worker-reports/2026-12-12_j1b-review-fair-ratio-polarized-a-b-regression_29cc97.md) |
| 43 | J3 guided roulette | 40 facets 26.1 ms against deterministic 13.4 ms; 2-D 9 433 rays against 9 351; fold 3 539 against 3 150 | opt-in; default stays `EyeboxAware` | `cb03ec9` | [`2026-12-12_taffeta-phase-j3-learned-survival-probabilities-for-roulette_2c2d35.md`](results-data/worker-reports/2026-12-12_taffeta-phase-j3-learned-survival-probabilities-for-roulette_2c2d35.md) |
| 44 | J3 round 2: cutoff bias and an honest stop rule | guided cutoff bias 2.2 / 28.0 / 2.0 % at 1e-4 fixed; conservative rule puts ≥ 87.5 % of runs ≤ 1.1 % at 1 % for ~2.4× the rays | `StopRule::Conservative` opt-in | `cb03ec9` | [`2026-12-12_taffeta-phase-j3-round-2-phase-h-config-honest-estimate_70652b.md`](results-data/worker-reports/2026-12-12_taffeta-phase-j3-round-2-phase-h-config-honest-estimate_70652b.md) |
| 45 | J2 scrambled-Sobol roulette draws, go/no-go | 1.09× / 1.20× / 0.96× fewer rays against a ≥ 1.5× bar; variance slope still near −1 | **no-go**; code stays on `experiment/j2-rqmc` (`c8d4c8f`) | `ce11a85` | [`2026-12-12_taffeta-phase-j2-rqmc-roulette-draws-go-no-go_48ff4a.md`](results-data/worker-reports/2026-12-12_taffeta-phase-j2-rqmc-roulette-draws-go-no-go_48ff4a.md) |
| 46 | J2b where RQMC does pay | 5-D source: 5.5× lower error at equal N (≈31× fewer rays), 3.3–4.3× on 2-D; geometric MTF slopes −1.16…−1.24 against −0.50, > 100× fewer rays | accepted: K2/K3/K4 designed from it | `9431d07` (plan), experiment | [`2026-12-12_taffeta-j2b-demanding-rqmc-check-high-n-uniformity-mtf_56571f.md`](results-data/worker-reports/2026-12-12_taffeta-j2b-demanding-rqmc-check-high-n-uniformity-mtf_56571f.md) |
| 47 | K2 scrambled Sobol in core | 32-D Joe–Kuo D6, Owen scrambling, five stratification-preserving maps | accepted | `e525c41` | [`2026-12-12_taffeta-phase-k-k2-sobol-in-core-then-k1-unbiased-roulette-c_5b0308.md`](results-data/worker-reports/2026-12-12_taffeta-phase-k-k2-sobol-in-core-then-k1-unbiased-roulette-c_5b0308.md) |
| 48 | K1 an unbiased roulette cutoff | 0.1 % request: 0.0752 % (40 facets) and 0.0776 % (2-D) where truncation stalled at 0.505 / 0.470 %; 1 % ray count −6.8 % / −5.3 % | owner made `CutoffPolicy::Roulette` the default | `e525c41` | same report |
| 49 | K1 review: remove a deterministic-path regression | const-generic loops; A/B +0.11 % scalar, +0.36 % polarized, roulette +1.69 / +0.88 % | accepted | `e525c41` | [`2026-12-12_k1-review-roulette-default-deterministic-path-regression_712302.md`](results-data/worker-reports/2026-12-12_k1-review-roulette-default-deterministic-path-regression_712302.md) |
| 50 | K3 a sampled source with uniformity error bars | B1 through the public API: 20,992 → 1,024 rays (20.5×) on 40 facets, 2.4× on 2-D; calibration 0.871–1.135 | accepted | `4343b3c` | [`2026-12-12_k3-sampled-source-and-uniformity-with-error-bars_60ea39.md`](results-data/worker-reports/2026-12-12_k3-sampled-source-and-uniformity-with-error-bars_60ea39.md) |
| 51 | K3 review: uniformity calibration | jackknife never understates at B ≥ 8 (min/max 0.830–1.224); per-batch spread 1.28–1.42 with a Jensen bias | `MIN_UNIFORMITY_BATCHES = 8` | `4343b3c` | [`2026-12-12_k3-review-uniformity-error-bar-calibration_0c79ad.md`](results-data/worker-reports/2026-12-12_k3-review-uniformity-error-bar-calibration_0c79ad.md) |
| 52 | K4 a sampled geometric MTF | 1 % with 1 024 Sobol rays: 128× on axis, 32× off axis (mono), 128× / 64× (band) against pseudo; calibration 0.931–0.963 | accepted | `4343b3c` | [`2026-12-12_k4-a-sampled-geometric-mtf-with-error-bars-taffeta-seq_a65ac0.md`](results-data/worker-reports/2026-12-12_k4-a-sampled-geometric-mtf-with-error-bars-taffeta-seq_a65ac0.md) |
| 53 | K5 Python for Phase K, with J4 folded in | 94 pytest, `mypy --strict` clean, 127 names in the API reference | accepted; nothing published | `a5a018e` | [`2026-12-12_k5-python-bindings-for-phase-k-with-j4-folded-in-crates-taff_80229e.md`](results-data/worker-reports/2026-12-12_k5-python-bindings-for-phase-k-with-j4-folded-in-crates-taff_80229e.md) |
| 54 | Catalogue-scoped glass lookup and named coatings | a SCHOTT `BAF2` and a crystal `BaF2` no longer collide; ties reported, not silently picked | accepted, additive | `abfe03c` | [`2026-12-12_catalogue-scoped-glass-lookup-and-named-coatings_0dcec0.md`](results-data/worker-reports/2026-12-12_catalogue-scoped-glass-lookup-and-named-coatings_0dcec0.md) |
| 55 | Format 1 documents (`taffeta.component/1`, `taffeta.assembly/1`) and the bridge into the engine | E001–E025, W001–W009; example documents load and trace | accepted; `docs/format-1.md` is the spec | `82d0140`, `ef15efd` | no separate worker report survives for the bridge; the spec is `docs/format-1.md` |

### 2026-12-13 — licence, Format 1 against ISO 10110, colour, light levels, beams, control variates, weight windows

| # | What was attempted | Measured result | Decision | Commit | Report |
|---|---|---|---|---|---|
| 56 | Relicense under MPL-2.0 | upstream MIT notices moved into `licenses/`; the wheel carries them | accepted by the owner | `f5b5c55` | — |
| 57 | T7a P1/P2: Format 1 against ISO 10110 | new fields for -18 material scopes, -8 texture, edges, test areas, -5 slope, -14 `13/` wavefront, -9 coating requirement; codes E028–E042, W011–W015 | accepted, additive | `d5b2e4c`, `12aceeb`, `c30a9b2` | [`2026-12-13_task-format-1-additions-for-iso-10110-step-t7a-p1_049cbd.md`](results-data/worker-reports/2026-12-13_task-format-1-additions-for-iso-10110-step-t7a-p1_049cbd.md) (+ p2 first and second chance) |
| 58 | One-shot rustfmt adoption | `max_width 120`, nine `#[rustfmt::skip]` attributes on hand-aligned data tables | accepted | `2928962`, `2ed5312`, `e83932e` | [`2026-12-13_task-one-shot-rustfmt-adoption-for-taffeta_b9df08.md`](results-data/worker-reports/2026-12-13_task-one-shot-rustfmt-adoption-for-taffeta_b9df08.md) |
| 59 | navette 0.12.0 (MPL-2.0, public CIE tables) | workspace `ndarray` 0.16 follows | accepted | `bc49500` | — |
| 60 | C1 `taffeta-color` and viewer ray colours | D65 xy (0.3127, 0.3290) to 1e-4; 683.002 lm/W at 555 nm to 0.1 %; equal-energy efficacy 182.45783605751407 lm/W to 1e-9; CCT 6504 K | accepted; the viewer's hand-made ramp replaced | `91448fd` | [`2026-12-13_c1-taffeta-color-on-navette-0-12-viewer-ray-colours_9bf380.md`](results-data/worker-reports/2026-12-13_c1-taffeta-color-on-navette-0-12-viewer-ray-colours_9bf380.md) |
| 61 | L1 light-level maps: `Estimator`, binning behind it, ray tubes | defocused f/40 disc, 397 rays: tubes 0.53 % RMS against the analytic value, binning 22.05 %; tubes agree with 1e-5-ray binning to 0.0185 % RMS; estimate 27.7 % of trace time (target 10 % missed) | accepted, cost recorded as open | `77bed0a` | [`2026-12-13_l1-estimator-interface-binning-ray-tubes-seq_a3885a.md`](results-data/worker-reports/2026-12-13_l1-estimator-interface-binning-ray-tubes-seq_a3885a.md) |
| 62 | L2 curvature uncertainty, Sobol Delaunay tubes, parallel raster | uncertainty closes 86.7 → 99.9 % of the Gaussian peak error as h halves; slopes raw 1.983 → corrected 3.181; exact quadratics to < 1e-11; raster 10.0 % of trace at 32 threads (15.6 % at 1), bit-identical across thread counts | accepted, target met | `6ab62ca` | [`2026-12-13_l2-tube-uncertainty-estimate-accuracy-targets-sobol-tubes-pa_152cc3.md`](results-data/worker-reports/2026-12-13_l2-tube-uncertainty-estimate-accuracy-targets-sobol-tubes-pa_152cc3.md) |
| 63 | M1 exact polygon beam tracing | ledgers ≤ 5.6e-16, Stokes < 1e-9, 1.05 M-ray roulette agrees at 1.90σ; 2-D plate 535×, 8-facet 21.8×, 40-facet 12.5×, slab fast path 2.39× | accepted; 100× met on the plate only | `404b4d6` | [`2026-12-13_m1-exact-polygon-beam-tracing-for-planar-waveguides_4ee578.md`](results-data/worker-reports/2026-12-13_m1-exact-polygon-beam-tracing-for-planar-waveguides_4ee578.md) |
| 64 | Plan review notes for L1, M1, L2 | the M1 "within 1e-9 of the ray grid" target corrected to an edge-quantisation term | target re-stated, test now checks the closed form at every grid size | `eeba19d` | plan §"Review notes (2026-12-13)" |
| 65 | M1b merging beams into polygon arrangements | 2-D plate 1510× over roulette; **missed** on the facet arrays (8-facet 4.0×, 40-facet 0.7×, 512 657 pieces) because ghost reflections are incommensurate | accepted as a partial result; `Auto` policy requested | `28d4585` | [`2026-12-13_m1b-merge-beams-into-polygon-arrangements_4a99b1.md`](results-data/worker-reports/2026-12-13_m1b-merge-beams-into-polygon-arrangements_4a99b1.md) |
| 66 | M1b follow-up: `MergePolicy::Auto` with a per-piece cutoff | 2-D plate 1741×; 8-facet 0.88× of unmerged; 40-facet 0.58× (41 ms against 71 ms) with 12 790 pieces against 13 911 beams | `Auto` made the default; the tests that compare against unmerged beams now start from `m1_config()` (`MergePolicy::None`), and `default_config_is_auto_geometry_with_piece_cutoff_and_agrees_with_m1` pins the new default | `af2044c` | [`2026-12-13_m1b-follow-up-auto-merge-policy-never-slower-than-none_a62572.md`](results-data/worker-reports/2026-12-13_m1b-follow-up-auto-merge-policy-never-slower-than-none_a62572.md) |
| 67 | L3 waveguide ray-tube maps: an incremental path key on every detector hit, sheets per (field, wavelength, detector, path), `Eyebox::irradiance_map`, `Uniformity::from_irradiance`, pupil-disc sweeps | interior cells agree with unmerged M1 beams to 1e-9 on three planar benches; energy closes to 1e-12 (9.99e-16 on the 40-facet cascade, 89 sheets, 9 610 torn tubes); curved plate + point source put 95.31 % of 2 304 interior cells inside the 95 % CI of a 1e7-ray reference; 64×64 map 7.07 % of trace time at 32 threads (1.93 % at 1); bit-identical at 1/4/8 threads; path key 2.42–3.59 % of the trace, then −0.49…+0.68 % after the `is_regional` skip | accepted | `0c3a228`, `971810e` | [`2026-12-13_l3-ray-tube-light-level-maps-for-the-waveguide_9169cd.md`](results-data/worker-reports/2026-12-13_l3-ray-tube-light-level-maps-for-the-waveguide_9169cd.md), [`2026-12-13_l3-follow-up-path-key-hot-path-a-b-ci-coverage-breakdown_b6ed4a.md`](results-data/worker-reports/2026-12-13_l3-follow-up-path-key-hot-path-a-b-ci-coverage-breakdown_b6ed4a.md) |
| 68 | M2 shared-path polarized-vs-scalar control variates, with common random numbers as a second tier | H2 40-facet: 149.8×/279.3× efficiency variance reduction (s/p), 43.1×/206.5× map RMS, at 0.952× per-ray time; wall clock to 0.2 % RMS 1.47× including the M1 control build and 29.5× excluding it; unbiased over 256 seeds against a 1e7-ray reference; CRN 1.2–2.1× on curved against planar, z = 0.51 | accepted; the bit-for-bit drift guard caught an RNG-order divergence and the variance ratios were re-measured after the fix | `03b6244` | [`2026-12-13_m2-control-variates-for-stochastic-waveguide-runs_086236.md`](results-data/worker-reports/2026-12-13_m2-control-variates-for-stochastic-waveguide-runs_086236.md), [`2026-12-13_m2-follow-up-drift-guard-between-the-cv-loop-and-the-polariz_489a8d.md`](results-data/worker-reports/2026-12-13_m2-follow-up-drift-guard-between-the-cv-loop-and-the-polariz_489a8d.md) |
| 69 | M3 ADRRS weight windows: roulette and splitting from an adjoint importance, taken exactly from an M1 forward + backprop or learned from a J3 pilot | rays to 1 % against J3 3.97× (40-facet, beam adjoint), >18.7× (2-D facets, efficiency) and 120× (uniformity), 5.91× (2-D plate); M3+M2 39× lower variance per ray than M2 alone; worst 256-seed bias 2.90 SE (2-D plate); splits per path 1.00 mean and 1 maximum on all three scenes | accepted, opt-in through `Tracer::with_weight_window`; `TraceConfig` unchanged and still `Copy` | `1e3dcee` | [`2026-12-13_m3-adrrs-weight-windows-roulette-splitting-from-adjoint-impo_b92694.md`](results-data/worker-reports/2026-12-13_m3-adrrs-weight-windows-roulette-splitting-from-adjoint-impo_b92694.md), [`2026-12-13_m3-send-the-acceptance-tables-regression-a-b-traceconfig-cop_3bf3c6.md`](results-data/worker-reports/2026-12-13_m3-send-the-acceptance-tables-regression-a-b-traceconfig-cop_3bf3c6.md) |
| 70 | Plan review notes for M1b, L3, M2 and M3, and the "which method when" rule | no measurement of its own; it is the only record of the M2 RNG-order divergence and of the 20-batch confidence-interval lesson | recorded | `4b12e94` | plan §"Review notes (2026-12-13, later)" |

### 2026-12-14 — the prism builder, and the `Frame` bug it found

Branch `opticsWolf/prism-py` when this was written, on two engine commits made
on 2026-12-13; all three are now on `main` as `ed2cc73` (the engine), `d1523b9`
(the sections and the solid) and `c021995` (the Python bindings).

| # | What was attempted | Measured result | Decision | Commit | Report |
|---|---|---|---|---|---|
| 71 | `Frame::is_unrotated` reading nalgebra's quaternion slots | a half turn about x (`(1, 0, 0, 0)`) was "unrotated" and the identity `(0, 0, 0, 1)` never was, so every point and direction of such a frame skipped the rotation; fixing it exposed a masked sign error in `to_local_point`'s fast path, without which 16 waveguide tests fail | accepted; only exact-matrix frames were exposed (§3.7, §7) | `d268281` | — |
| 72 | Classical prisms as closed solids of plane facets | minimum deviation 37.180756° (closed form 37.180756°, 1.1e-16 rad apart), the 90° TIR turn at the 45° hypotenuse, the Dove's parallel inverted exit at y = 8.964325 / 5.964325 mm for y₀ = 5 / 8 mm; face apertures tile the solid, every corner on exactly two faces; ledgers close | accepted; 10 Rust tests | `e152c32` | — |
| 73 | Python bindings for the prism builder | `PrismSection`, `PrismBuilder` and `Prism` bound; a prism is a scene owner beside `Plate`, `Cascade` and `FacetArray`; 10 new pytest, 105 in the wheel, `mypy --strict` clean; the same closed forms to 1e-9 from Python | accepted; nothing published | head of `opticsWolf/prism-py`, landed as `c021995` | — |

### 2026-12-14 — L4 ray differentials, L5 adaptive KDE, and the bindings for both

Two estimators for the case L1–L3 leave open, a stochastic trace with no source
topology: a footprint per ray (L4) and a bandwidth per hit (L5). Both are
opt-in, and both leave the default loops untouched in codegen.

| # | What was attempted | Measured result | Decision | Commit | Report |
|---|---|---|---|---|---|
| 74 | L4 ray differentials, first version: a 6-f64 launch state promoted to 12 on the first interaction that makes the other pair non-zero, exact `Geometry::shape_operator` for conic, asphere, biconic, toroidal, Forbes and XY-polynomial surfaces plus a finite-difference fallback, `DifferentialEstimator` behind `Estimator`, opt-in wiring in both tracers | Generalized Coddington `< 1e-10` relative on three tilted off-axis chains; whole-ray finite differences at `O(h²)`, `1.541e-11` on `dp` and `1.590e-12` on `dd` at `h = 1e-3`; singlet against `RayTubes` 0.0884 % RMS / 0.1811 % max; planar waveguide against M1 `0.0000 %`; roulette 96.0 % energy and 94.0 % interior-cell CI coverage against a 10⁷-ray reference, polarized H2 93.3 % (28/30); reduced representation 1.43× faster than always-full; 1.29× (seq) and 1.13× (waveguide) with differentials on | accepted on the branch; the three review rows below followed | `bbc7faa` (branch), landed as `11c9f60` | [`2026-12-13_l4-ray-differentials_66070e.md`](results-data/worker-reports/2026-12-13_l4-ray-differentials_66070e.md) |
| 75 | L4 review: an A/B against `main`, not differentials-off against differentials-on | the first layout — a 48-byte `Option<Footprint2D>` on `DetectorHit`, `Option<RayDifferential>` passed by value, all eight const-generic arms instantiated in `trace.rs` — cost +6–13 % on the off path and +6.8 % on the seq scalar trace. Moving the seq arms to `differential.rs`, the waveguide's to `trace_diff.rs` (separate CGUs), `pending_diff` out of `LoopScratch` and the footprints into an 8-byte `Option<Box<Vec<Footprint2D>>>` on `TraceResult` removed it: 8 off-path workloads read −17.5 … +3.2 %, all but one row with overlapping ranges | accepted; the off path is within noise of `main`, and the −17.5 % is not claimed (§7) | `3b4dcc2`, landed as `11c9f60` | [`2026-12-14_l4-review-thinlens-transport-off-path-a-b-vs-main-polarized-_82d283.md`](results-data/worker-reports/2026-12-14_l4-review-thinlens-transport-off-path-a-b-vs-main-polarized-_82d283.md) |
| 76 | L4 review: exact `ThinLens` transport, and a refusal for every other direction-changing `Transmitted` branch | the first version passed ThinLens rays through with no `−dp/f` term — a silently wrong footprint. The exact local tangent map matches whole-ray finite differences at `O(h²)` (`< 1e-9` on `dp`, `< 1e-10` on `dd`) and the closed-form `f = 50 mm` focus, including a 15°-tilted lens focusing at `f / cos 15°`; any other `Transmitted` deflector now sets `valid = false`, is counted in `invalid_rays` / `invalid_energy` and warned about instead of splatted | accepted | `3b4dcc2`, landed as `11c9f60` | same report |
| 77 | L4 review: polarized waveguide differentials | `const DIFFERENTIALS: bool` on `trace_polarized_loop` with `Eyebox::irradiance_map_polarized_differentials` and `…_batches`; polarized and scalar differential maps agree to `< 1e-12` on polarization-independent coatings; the polarized H2 8-facet map reads `0.683410` against the 10⁷-ray binned `0.683437`, 28/30 = 93.3 % 95 % t-CI coverage | accepted; the first version had no polarized path at all | `3b4dcc2`, landed as `11c9f60` | same report |
| 78 | L5 adaptive KDE: `AdaptiveKde` with a kiddo k-NN rule and an Abramson pilot rule, `ProgressiveKde`, reflected boundaries, and the Python bindings for L1–L5, M2 and M3 | both adaptive rules beat opossum's fixed Silverman by 2.1–2.7× — peak error 15.3 / 6.7 / 2.8 / 2.0 % (k-NN) and 14.6 / 6.5 / 2.5 / 1.7 % (Abramson) at 10²…10⁵ hits against 33 / 17 / 7 % for one global bandwidth; 13.8–24.1 ms at 10⁵ hits and 129.8–270.9 ms at 10⁶; energy closes to `< 1e-12` with reflected boundaries; bit-identical at 1/4/8 threads; 111 pytest and `mypy --strict` clean | accepted on the branch; the four review rows below followed | `30121dc` (branch), landed as `e69cf62` | [`2026-12-14_l5-adaptive-kde-and-python-bindings-for-light-level-maps_a88d14.md`](results-data/worker-reports/2026-12-14_l5-adaptive-kde-and-python-bindings-for-light-level-maps_a88d14.md) |
| 79 | L5 review: the progressive citation, and its convergence table | the first version cited Hachisuka et al. 2008 for what is the Knaus and Zwicker 2011 average-of-passes formulation; both are now cited, each for its own half. Its 64-pass single-seed table looked as if the peak did not converge. It does: 128 seeds × 1 024 passes give −1.97 % ± 0.08 % against −1.93 % predicted from `bias₁ · mean(s_p²)` (`bias₁ = −9.89 % ± 0.25 %` over 2 048 seeds), RMS 0.73 %, `map.peak()` −1.93 % ± 0.08 %. The single-pass figure was masked by max-over-cells order-statistic noise | accepted; §7 keeps both readings | `4b02b22`, landed as `e69cf62` | [`2026-12-14_l5-review-progressive-convergence-kiddo-features-cell-area-b_7d33f2.md`](results-data/worker-reports/2026-12-14_l5-review-progressive-convergence-kiddo-features-cell-area-b_7d33f2.md) |
| 80 | L5 review: kiddo's default features | the defaults pulled in about 30 crates — `tracing`, `tracing-core`, `tracing-attributes`, `tracing-log`, `tracing-subscriber`, `windows-sys`, `half`, `fixed`, `bytemuck`, `crunchy`, `lazy_static`, `nu-ansi-term`, `pin-project-lite`, `sharded-slab`, `shlex`, `thread_local`, `valuable`, `cc`, `find-msvc-tools`. With `default-features = false` what remains is kiddo, aligned-vec/equator, `array-init`, `az`, `cmov`, `divrem`, `generator` (unconditional in kiddo), `log`, `windows-result`, `ordered-float` and `sorted-vec`; 5.3.3 is pinned in both `NOTICE.md` files | accepted; the tree loses the whole tracing stack | `4b02b22`, landed as `e69cf62` | same report |
| 81 | L5 review: the Python differential cell area, and the flat-top binning row | `Tracer.with_differentials()` defaulted to a flat 1 mm² — a silent wrong absolute level. The area now comes from `SourceGrid.pupil`, and a raw ray batch without `cell_area_mm2` is refused with `ValueError`. The flat-top binning row had been measured on a 0.1 mm grid that the 0.5 mm-spaced rays leave 96 % empty; re-run on the L2 1.6 mm bore grid it reads edge radius 3.3045 mm, edge error 0.3955 mm, 2.480 % peak and 1.653 % mean bore leakage | accepted | `4b02b22`, landed as `e69cf62` | same report |

### 2026-12-14 — hero wavelengths, and colour per eyebox cell

The two items the plan asked for on 2026-12-13 (`docs/plan-2026-12.md`, "After
Phase K: multi-line spectral source and hero wavelengths"), one line each: the
spectral source and the sampler for it, then the colour map that consumes it.
Each landed on `main` with a review already folded in, and rows 83–85 and 87 are
those corrections. The trace loops are 0 lines changed on both branches.

| # | What was attempted | Measured result | Decision | Commit | Report |
|---|---|---|---|---|---|
| 82 | H: a multi-line `SpectralSource` (five line shapes, inverse CDF on the merged knot grid, `EqualPower` and `EqualSpacing` discrete sets) and a hero-wavelength tracer for the scalar and polarized waveguide loops, `Split`/`Terminate` on a dispersive branch | D65 xy RMS `7.71e-5` at `256×4`; prism `Terminate` and `Split` unbiased within `3σ`; `4 == 4` terminations for four refraction events on the dispersive cascade; `1/4/8` threads bit-identical; 115 pytest and `mypy --strict` clean | accepted; two of the first report's headline claims were withdrawn in review (rows 83–84) | `0bd2c13` (branch), landed as `092b8c5` | [`2026-12-14_h-multi-line-spectral-source-and-hero-wavelengths_d9d68d.md`](results-data/worker-reports/2026-12-14_h-multi-line-spectral-source-and-hero-wavelengths_d9d68d.md) |
| 83 | H review: what the hero sampler was compared against | the first claim was "beats uniform by >256× samples", measured against a pseudo-random uniform baseline. The fair six-way table (Sobol and Pseudo × Hero4+Prod, Single1+Prod, Single1+Unif) reads ~2× fewer samples than single-λ with the product density and 3–4× fewer than uniform under Sobol; ~59× holds only against pseudo-random | claim replaced by the six-way table | `092b8c5` | same, §3 |
| 84 | H review: the colour-error metric, and the dispersive case that was missing | the first variance benchmark compared two ΔE00-to-white values, which is not a colour error. With per-cell ΔE00 between estimate and reference (`XyzMap::delta_e2000_against`) the claim fell from `13.17×` to `9.32×` (`1.39×` density × `6.71×` rotation). The dispersive case was then measured: `8.12×` Split / `0.31×` Terminate on the N-BK7 cascade, `3.77×` / `0.66×` on the dispersive-entry prism | corrected, and `Terminate` marked wrong for colour | `092b8c5` | same, §4 |
| 85 | H review: narrow lines, `inv_pdf`, the drift guard and the off-path A/B | 0.05 nm laser lines were lost on the 0.1 nm product grid; merging the source's knots resolves them to `<1e-6` against `lines_to_xyz`. `HeroDetectorHit::inv_pdf` is now documented diagnostic-only, so it cannot be counted twice. The four-fixture drift guard at `1e-12` caught a polarized launch-basis bug. The first A/B read `+10 %` on the expansion plate at 32 threads; 15 single-thread pairs read `+1.82 %` / `−1.05 %`, within spread | accepted; the off path is within noise of `main` | `092b8c5` | same, §5 and §6 |
| 86 | C: colour per eyebox cell — `ColourMap` with per-cell XYZ, xy, u′v′, McCamy CCT and a validity flag, Δu′v′ and ΔE00 against four whites, luminance uniformity, the display summaries, and error bars from `B` batches | lossless D65 `ΔE00 ≤ 0.1` and `Δu′v′ ≤ 1e-4`; 95 % intervals cover a 10⁷-ray reference in `93.41–94.78 %` across X, Y, Z, u′, v′ and ΔE00 (3 200 observations); one shared KDE bandwidth set keeps a pure luminance edge at `Δu′v′ ≤ 1e-3`; `1/4/8` threads bit-identical; 118 pytest | accepted; `trace.rs` and `hero.rs` 0 lines changed | `e649dcc` (branch), landed as `5980505` | [`2026-12-14_c-review-circular-edge-bias-reference_0e09bb.md`](results-data/worker-reports/2026-12-14_c-review-circular-edge-bias-reference_0e09bb.md) |
| 87 | C review: the sharp-edge bias table had a circular reference | `Binned (Nearest)` scored `0.0000` because the reference was the same estimator on the same `65,536×4` rays. A closed-form reference (exact coated/uncoated cell area fractions × `S_D65 · T_coated · CMF`) and both grid alignments give Nearest's true MC floor (`0.0054` with the edge on a cell wall, `0.1061` mid-cell) and `CloudInCell`'s alignment-dependent bias (`2.10` on a wall against `0.024` mid-cell) | tables replaced; `0.106` on 15 columns is the realistic figure | `1f9d49d` (branch), landed as `5980505` | same, §3.3 and §4 |

### 2026-12-14 — the viewer colour dashboard, M1c re-weighting, the roof prisms, and the plan after them

The three items the plan had queued behind the colour map, each landed on `main`
with its review already folded in, and the plan entry that follows them. The
engine trace loops stay 0 lines changed on the M1c branch; the viewer colour work
touches only `viewer/`.

| # | What was attempted | Measured result | Decision | Commit | Report |
|---|---|---|---|---|---|
| 88 | V: a spectral colour dashboard in the viewer on `gpui-px`/`gpui-d3rs` — a cancellable hero trace on the background executor, D65, LED-triplet and laser-triplet sources, the source spectrum, the true-colour eyebox image with exposure, Δu′v′/ΔE00/luminance/CCT heatmaps with JND contours, the u′v′ diagram with a white-centred inset, and the summary with 95 % intervals | the cascade's first D65 map 869 ms from preset load for a 55.5 ms colour job; 192 lit cells all within 0.004 Δu′v′ of D65; viewer render mean 0.17 ms of CPU during the job | accepted on the branch; the native shell moved to `gpui` 0.2.2 with `gpui-component` 0.5.1, because `gpui-px` 0.5.10 needs upstream `gpui` 0.2 and `gpui-kit` 0.13 could not share it — the owner's decision, not a defect | `daf7f3a` (branch), landed as `a272d66` | [`2026-12-14_v-display-colour-through-navette-in-the-viewer-with-gpui-px-_ad27e7.md`](results-data/worker-reports/2026-12-14_v-display-colour-through-navette-in-the-viewer-with-gpui-px-_ad27e7.md) |
| 89 | Viewer colour review: ΔE00 had read as a luminance map | full ΔE00 peaked at 48.7 on a cascade whose Δu′v′ peak is 0.0031, because every cell was compared with the white at the scene's luminance and the cells span about 40× in Y; comparing each cell with the white scaled to that cell's own Y, chroma only, reads 3.89 | accepted as the default, with the full ΔE00 kept as a toggle; `chroma_delta_e_is_independent_of_lightness` pins chroma-only at `< 1e-9` across two cells of different Y while the full value there is `> 1` | `d9b663c`, landed as `a272d66` | [`2026-12-14_viewer-colour-review-chroma-only-deltae00-u-v-zoom-tick-form_69c3ff.md`](results-data/worker-reports/2026-12-14_viewer-colour-review-chroma-only-deltae00-u-v-zoom-tick-form_69c3ff.md) |
| 90 | M1c, first version: `ScalarReweightTable` over sparse `(surface, region, branch)` monomials, `PolarizedReweightTable` over a prefix trie of 2×2 Jones matrices, `SpectralPolarizedReweightTable`, and the Python bindings | 0.0037 ms per scalar design; 0.0618 ms polarized at `1e-4` and 0.1322 ms at `1e-6`; 0.54 ms spectral at 16 λ and 1.11 ms at 64 λ; agreement with a full retrace `< 1e-12` on the 8-facet array and the 40-mirror cascade | accepted on the branch; the four review items below followed | `b245a6a`, `92c3513` | [`2026-12-14_m1c-trace-once-re-weight-scalar-and-polarized_d1fcf1.md`](results-data/worker-reports/2026-12-14_m1c-trace-once-re-weight-scalar-and-polarized_d1fcf1.md) |
| 91 | M1c review: the topology check both ways, cut leaves with `culled_power_bound` on every evaluation, exactness proven where the speed was quoted (the 40-facet array), and a reusable evaluator workspace | 0.0051 ms scalar `[0.0050..0.0054]`; Jones 0.0858 ms at `1e-4` `[0.0853..0.0865]` and 0.4691 ms at `1e-6`; prefix cache 14.48× / 15.74× over the uncached walk; 2×2 coherency 3.04–3.19× over 4×4 Mueller; 64 λ in 0.7097 ms; 40-facet exactness `< 1e-12` for 6 states × 3 designs; the bound covered `\|reweight − retrace(0)\|` on every design at `1e-4` and `1e-6` | accepted; the merged table needs a signature-preserving trace, which `trace_scalar_reweight` does by default (`MergePolicy::Signature`) | `a754dce` | [`docs/m1c-reweighting-report.md`](m1c-reweighting-report.md), same worker report |
| 92 | The pentaprism and the roof prisms as closed solids: `WallBehaviour::Mirror` (an ideal reflector), `PrismSection::pentaprism`, `solid.rs` (`Polyhedron`, `from_half_spaces`), `roof.rs` (`amici_roof`, `roof_pentaprism`, a settable ridge angle), and the Python classes | quarter turn `≤ 2.9e-16` for 24 directions in and out of the section; the Amici's 90° by two TIRs at 60°, 18.8° inside the critical angle; `det +1` where the plain prism reads `−1`; ridge error against `n·√2·sin(2ε)` within `6.5e-8` relative; watertight with Euler, volume by divergence `3.3e-16` relative, `10⁵` interior rays each meeting exactly one face | accepted on the branch `cc08c4e`; the review below followed | `cc08c4e`, landed as `2bd2ae7` | [`2026-12-14_roof-prisms-and-pentaprism_7685e3.md`](results-data/worker-reports/2026-12-14_roof-prisms-and-pentaprism_7685e3.md), [`docs/roof-pentaprism-report.md`](roof-pentaprism-report.md) |
| 93 | Roof review: a 3-D field oracle instead of a Stokes pair, the ridge's closed form instead of a textbook figure, the roof pentaprism measured out of plane, the suspected TIR-field bug, and the ideal-mirror amplitude bug the oracle exposed in core | exit field equal to the oracle component by component to `1.2e-15` over five states and both roof orders (`1.4e-15` on the roof pentaprism's roof pair); out-of-plane map `3.7e-14` with `det = −1`; the TIR field is the reflected one to `1e-16`, not a bug; an uncoated ideal mirror between two media had a glass–air window's amplitudes, about 2 % of the power at 22.5°, and now answers its own `√weight` | accepted; the TIR field is documented and pinned rather than changed | `bdc9b71`, `42c5261`, landed as `2bd2ae7` | [`2026-12-14_review-of-cc08c4e-four-items-before-it-lands_1dc088.md`](results-data/worker-reports/2026-12-14_review-of-cc08c4e-four-items-before-it-lands_1dc088.md) |
| 94 | The same mirror guard in M1c's estimator, `normalize_channel_pair`, left open by the roof review and sent back | re-weighting the mirrored pentaprism was out by `0.9996` relative — the delivered map `2.6e-4` of the retrace's, `2.4e3` low, and `2.7e-2` on the roofed part — and now matches a full polarized retrace to `3.5e-16` and `1.0e-15` for five input states; a design aimed at an uncoated ideal mirror is refused by name; existing M1c numbers are bit-for-bit unchanged | accepted | `707f6e6`, landed as `2bd2ae7` | [`2026-12-14_close-the-reweight-mirror-guard-now_d2a419.md`](results-data/worker-reports/2026-12-14_close-the-reweight-mirror-guard-now_d2a419.md) |
| 95 | Plan: P1–P4 after the roof prisms, every one opt-in | no measurement of its own: the roof's pupil split and ridge width through a Jones pupil into the existing PSF/MTF (P1), phase-correcting roof coatings and a P-coating design helper, after checking thin films past the critical angle (P2), compound prisms of convex parts, cemented or air-spaced (P3), and concave solids only if a need appears (P4) | recorded; the default stays the bare TIR roof, ideal mirrors, convex solids and no diffraction | `11f7ac2` | plan §"After the roof prisms: pupil splitting, roof coatings, compound solids" |

### 2026-12-15 — the viewer refinement

| # | What was attempted | Measured result | Decision | Commit | Report |
|---|---|---|---|---|---|
| 96 | Viewer refinement: four viewports (perspective, top, side, front) with maximize and per-cell fit, a ray-tracer config pane, a docked colour/sources/hero pane, an RGB source editor with a locked catalogue, a hero batch table and plot, tooltips, light and dark themes, and inspector edits with undo/redo | 40-mirror cascade frame median `3.26 ms` for one maximized cell and `2.51 ms` for four cells; 64 edits per design with undo/redo; 38 workspace tests pass with formatting, Clippy and release build | accepted | `b07b717` | [`viewer/taffeta-viewer/refine-report.md`](../viewer/taffeta-viewer/refine-report.md) |

### 2026-12-16 — the wide BVH experiment

| # | What was attempted | Measured result | Decision | Commit | Report |
|---|---|---|---|---|---|
| 97 | `obvhs` 0.4.0 eight-wide BVH as `ObvhsBroadPhase` behind `BroadPhase`, default-off cargo feature `obvhs`, bit-identical to `LinearScan` and `Bvh` | 1.2–1.4× faster than `Bvh` above ~250 surfaces (`1.39×` at 5 006 surfaces), half the memory, but **3.2× slower on the 40-mirror cascade** (`0.31×`) | kept opt-in; `Bvh` stays the default; no surface-count threshold | `602e3b1` | [`docs/obvhs-broadphase-report.md`](obvhs-broadphase-report.md) |

### 2026-12-17 — coating side, incidence-aware re-weighting and detector Stokes

| # | What was attempted | Measured result | Decision | Commit | Report |
|---|---|---|---|---|---|
| 98 | `CoatingSide` and `Reversed`, facets/rows/mirrors/rims sides, `coat_top`/`coat_bottom` from the ambient side; the in-coupling prism as its own part (`coupler.rs`); `CascadeBuilder` through `FacetArrayBuilder` | media swap fixed: 1.40 design momentum arrived at `1.3507252762758684`, now `1.3999999999999997`; film grade 20 → 50 nm became 30 → 60 nm; cascade bit-identical (`0.998×` median, paired `−0.0007 ± 0.0158 ms`); Python suite 137 passed | accepted; facet-array numbers regenerated | `bd4f01d` | [`docs/coating-side-report.md`](coating-side-report.md) |
| 99 | Audit of coating side: wedge launch validation, Sobol H2 reference, honest film-grade and tube-sheet fixtures, two open bugs recorded | launch that cannot cross into the plate now refused on every edge; H2 reference on 16,384 Sobol points reads `0.135580` against roulette `0.137300 ± 0.001287`; scalar table ambiguous past depth 11; detector Stokes summed in hit bases | wedge/Sobol/fixtures fixed; two bugs opened and closed in rows 100 and 103 | `d5b98f6` | [`docs/coating-side-audit.md`](coating-side-audit.md) |
| 100 | Scalar/spectral re-weight tables keyed on incidence cosine and side; detector Stokes carried into detector x/y before summing | depth 10–14 exact: scalar cell errors `1.73e-18` (None), `3.64e-17` (Signature), XYZ `2.60e-18`; `FACET_SCALAR_DEPTH` back to 14; two y-polarized beams give `(1, −1, 0, 0)`; 40-facet weight-window S1/S2/S3 `1.04/0.52/0.49 SE` on 512 seeds | accepted | `acb5f6b` | [`docs/reweight-stokes-report.md`](reweight-stokes-report.md) |
| 101 | Cost benchmark of incidence-aware re-weighting and detector-frame Stokes against `d5b98f6` | scalar build +4–27 %, facet evaluation +31–78 % (about `0.37–1.14 µs`), polarized and M1c within 9 %; Stokes deposit `3.916 → 9.095 µs` per 366 hits (`+5.18 µs`, `14.2 ns/hit`) | accepted; optimization followed | `891c48a` | [`docs/reweight-perf-report.md`](reweight-perf-report.md) |
| 102 | Optimize incidence-aware re-weighting and detector Stokes: compact scalar table, shared signature history, closed-form cached detector axes | scalar evaluation `0.47–0.76×` baseline, retained bytes `−17…26 %`, 8-facet Signature build `0.946×`; Stokes deposit `0.838×` (`9.709 → 8.133 µs`); net vs `d5b98f6` scalar eval `0.68–0.96×`, build `1.03–1.21×`, bytes `1.05–1.25×` | accepted | `b12f53d` | [`docs/reweight-optimize-assessment.md`](reweight-optimize-assessment.md) |
| 103 | Detector Stokes: rotate the incidence Stokes vector by a cached 2×2 basis rotation instead of per-hit field projection | `6,144` hits match the field-projection oracle: S0 bit-identical, worst component `1.14e-15`; Stokes deposit `8.1448 → 6.1348 µs` per 366 hits (`0.7532×`, about −25 %) | accepted; old path kept only as test oracle | `736a146` | [`docs/stokes-rotation-report.md`](stokes-rotation-report.md) |
| 104 | Plan: D1 projecting sensor response, D2 coherent and partially coherent detection, and optional cheaper Stokes deposit (O1 per-beam rotation, O2 exact normal skip) | no measurement of its own; current detector stays the incoherent power-preserving rotation model, plan order D2 before D1 | recorded; D1/D2 and O1 opened in §6 | `89b47a2`, `027cbf6` | plan §"Detector response and coherence" |

### 2026-12-21 — opt-in wheel PGO

| # | What was attempted | Measured result | Decision | Commit | Report |
|---|---|---|---|---|---|
| 105 | Baseline x86-64 wheel built with `scripts/pgo-wheel.sh`, trained on the normal Rust tests | 1,233 instrumented Rust tests and 137 wheel tests passed. The 50,000-ray slab trace produced bit-identical arrays and improved from 431,571 to 476,054 rays/s median (1.103×), single-threaded on a shared Windows host. | opt-in native build script | working tree at `6dd424c` | [B1 wheel PGO report](pgo-wheel-report.md) |

## 3. Impact graph

Which change moved which metric, by how much, and what it enabled or blocked.
Every row is measured; the deltas are the ones the sources quote.

### 3.1 Tracing speed, sequential

| Change | Metric | Before → after | Fed into |
|---|---|---|---|
| E1 inlining, branch buffer, transparent-index door (`86e7533`) | seq trace per ray | 1.739 → 1.133 µs (−35 %) | E1's analysis row, F2's floor |
| C4 follow-up: column-major Zernike fit, `trace_with` (`4b848a5`) | 721-ray Seidel+OPD+Zernike | 2.089 → 1.763 ms | F2 still needed a cache |
| F2 Zernike basis cache + parallel bundle (`d0c490d`) | 721-ray analysis | 1.21 → 0.456 ms; fit 0.315 → 0.020 ms | made the ≤ 1 ms target reachable (met) |
| F2 pupil-grid reuse + parallel trace | diffraction MTF, 1 field | 7.19 → 4.03 ms; pupil trace 5.04 → 1.50 ms | K4's fast path |
| J1a packet kernel (`77a6c82`) | Cooke bundle, 721 rays | 1.11–1.14 → 3.63–3.67 M rays/s (3.22–3.26×) | every analysis that calls `trace_bundle`; K4, K5 |
| J1a under PGO + v3 (`77a6c82`) | same | 5.49 M rays/s (5.47×) | the local `pgo-v3.sh` recipe |
| J1a | MTF pupil stage, 1 / 8 threads | 2.52–2.59× / 2.32–2.40× | the diffraction MTF |
| J1a | Seidel+OPD(721)+Zernike, 1 / 8 threads | 2.36–2.53× / 2.05–2.17× | the analyses |
| J1b polarized packet (`e69c51f`) | Cooke polarized packet | 10.5 ms, 1.30× the scalar packet, 0.22× the scalar polarized tracer | the polarized analyses; 1.35× still open |
| I2 Horner + I5 cull (`6c41af4`) | sag+gradient per Newton step | −5…−6 %; Forbes departure 138 ns (5.0×) | every asphere/freeform trace |
| I4 identity self-intersection (`6c41af4`) | waveguide trace | −11…−14 % | the waveguide, W11→C1 chain |
| L4 seq differentials (`11c9f60`) | singlet differential trace, 3 169 rays | 2.338 ms against a scalar 1.815 ms (1.29×), estimator 0.126 ms | every opt-in `trace_with_differential` |
| L4 off-path A/B, seq rows (`11c9f60`) | scalar `trace_with` / packet `trace_bundle`, 7 057 rays | −0.38 % / +1.24 % against `main` `c021995`, ranges overlapping | the differential module is separate, so `trace.rs` and `packet/` keep their codegen |

### 3.2 Tracing speed, waveguide

| Change | Metric | Before → after | Fed into |
|---|---|---|---|
| BVH broad phase default (`0963484`) | 40-mirror cascade | 5.8× over the linear scan | C1's threshold study |
| W11 allocation-free loops (`26ce57d`) | expansion / Fresnel slab | 1.72 → 2.36 M; 2.67 → 3.32 M rays/s | the Phase B scorecard baseline |
| W11 | allocations per interaction | 1.29 → 0.13 (scalar), 0.35 → 0.16 (polarized); 1371 → 105 B | W11's polarized ratio |
| C1 walls off the tree (`4b848a5`) | cascade walls cost | +7…+17 % → −2.2 % median | kept walls affordable; full rim +54…60 % → +12.5 % |
| C1 `DEFAULT_MIN_SURFACES` (`4b848a5`) | first surface count where the tree wins | 8 → 7 | the automatic broad phase |
| I5 aperture-clipped cull (`6c41af4`) | Newton calls, waveguide search | −72…−74 % (freeform), −95…−99 % (stray) | stray-light scenes |
| I1 PGO (`64f41cc`) | Fresnel slab, cascade, facet array | 1.17×, 1.10–1.16×, 1.19× | local recipe only |
| I1 PGO + v3 | facet array deterministic 1e-6 | 1.34× | the largest single build-setting win |
| K1 cutoff roulette (`e525c41`) | 1 % ray count, 40 facets | −6.8 % with the bias floor removed | J3, J2 and H2b measurements become meaningful |
| L4 waveguide differentials (`11c9f60`) | expansion plate, 4 096 rays | 1.634 ms against 1.450 ms off (1.13×), estimator 0.158 ms | `Tracer::with_differentials` on the scalar and the polarized loop |
| L4 off-path A/B, waveguide rows (`11c9f60`) | H2 40-facet and 2-D plate, six workloads | −6.6 … +3.2 %, except one −17.5 % that is unexplained and not claimed (§7) | `trace_diff.rs` as its own CGU, `DetectorHit` and `LoopScratch` at their `main` layouts |
| `obvhs` wide BVH (`602e3b1`) | synthetic slab vs 40-mirror cascade | 1.2–1.4× over `Bvh` above ~250 surfaces and half the memory, but 3.2× slower on the 43-surface cascade | kept opt-in (`obvhs` feature off); §5.23 |
| Coating side and cascade on the facet builder (`bd4f01d`) | 40-mirror cascade `trace_field` | 0.9120 → 0.9105 ms median (0.998×), extraction 0.9432 → 0.9327 ms (0.989×), within noise | cascade bit-identical; §5.25 |

### 3.3 Polarization

| Change | Metric | Before → after | Fed into |
|---|---|---|---|
| Step 4b part 2 (`4a6752`) | seq / waveguide polarized cost | 1.55× / 1.16× scalar at introduction | the whole polarized line |
| W11 (`26ce57d`) | waveguide polarized/scalar | 2.72–2.99× → 1.71× | Phase B target |
| C2 Fresnel once per hit + `prt_with` (`4b848a5`) | waveguide / seq | 1.72× → 1.37×; 1.58× → 1.43× | Phase C targets met |
| F1 accumulation as a 2×2 (`d0c490d`) | ns per polarized surface | 146 → 76 | seq 1.86× → 1.42× |
| G1 per-thread branch buffer (`e63f13f`) | seq polarized/scalar | 1.45× → 1.40× | boundary of the 1.4× goal |
| H1 fused `Coating::answer` (`d1f754b`) | navette uncached polarized/scalar | ≈ 2× → 1.05× | real coatings are now nearly free |
| G1 invariants + F's `turning_pair` (`d0c490d`, `e63f13f`) | energy lost on conical orders | up to 60 % of one state, now 0 | 12 fixtures × 3 invariants pin it |
| Detector Stokes frame (`acb5f6b`, `736a146`) | eyebox Stokes deposit, 366 hits | incidence basis 3.916 → detector axes 9.095 µs (2.323×), cached closed-form axes 0.838× to 8.133, rotation 8.1448 → 6.1348 µs (0.7532×) | S0 byte-identical; orthogonal pair stays unpolarized; §5.28 |

### 3.4 Sampling and statistics

| Change | Metric | Before → after | Fed into |
|---|---|---|---|
| K1 unbiased cutoff (`e525c41`) | 0.1 % request, measured error | 0.505 % / 0.470 % → 0.0752 % / 0.0776 % | any target below 0.5 % |
| K1 | 1 % ray count | 0 % / −6.8 % (40 facets), −5.3 % / −2.8 % (2-D) | no cost for the fix |
| K2 Sobol in core (`e525c41`) | source and MTF sampling | 15 unit tests on stratification | K3, K4 |
| K3 (`4343b3c`) | rays to 1 %, deterministic 5-D source | 20,992 → 1,024 (20.5×) on 40 facets; 2.4× on 2-D. Repeated 2026-12-25: 18,944 → 1,024 (18.5×); 1.83× on 2-D | the owner's high-N MTF/uniformity work |
| K3 | uniformity calibration | jackknife within 0.830–1.224 at B ≥ 8; 0.857–1.159 when repeated 2026-12-25 | `MIN_UNIFORMITY_BATCHES = 8` |
| K4 (`4343b3c`) | geometric MTF at 1 % | 1 024 Sobol rays against 32 768–131 072 pseudo (32×–128×) | sampled MTF figures |
| J3 (`cb03ec9`) | honest stop rule | 1.40× / 1.50× inflation of the stopping estimate | conservative rule: ≥ 87.5 % of runs ≤ 1.1 %, ~2.4× rays |
| J2 (`ce11a85`) | roulette draws | 1.09× / 1.20× / 0.96× — no gain | no-go; effort redirected to K |
| M2 shared-path CV (`03b6244`) | H2 polarized efficiency variance per ray | 133.8×/150.5× at 0.934× per-ray time → 149.8×/279.3× at 0.952× | M2's ≥ 10× target met with margin |
| M2 drift guard (`03b6244`) | CV loop against the polarized loop | bit-for-bit over 196 cases; the guard caught an RNG-order divergence, which was fixed in the same commit | the CV loop cannot silently fork the physics |
| M3 weight windows (`1e3dcee`) | rays to 1 % against J3 | 3.97× / >18.7× / 5.91× (40 facets / 2-D facets / 2-D plate) | M3's ≥ 3× target met on all three |
| M3 + M2 (`1e3dcee`) | variance per ray, polarized H2 | 38.5× efficiency and 39.7× map RMS lower than M2 alone (2.611e-7 against 1.006e-5; 6.523e-6 against 2.589e-4) | wins in wall clock below about 0.05 % |
| M3 splitting (`1e3dcee`) | splits per path on the three scenes | 1.00 mean, 1 maximum, 0 cap hits; the adversarial table with `max_splits = 2` is the only place it fires (15.10 mean) | all of the measured gain is roulette |
| M3 `TraceConfig` (`1e3dcee`) | configuration type | `weight_window` moved to `Tracer::with_weight_window`; `TraceConfig` keeps all-`Copy` fields, three test files reverted to zero diff | no public break for existing callers |
| Incidence-aware scalar re-weighting (`acb5f6b`, `b12f53d`) | scalar table build, evaluation and bytes | against `d5b98f6`: build 1.03–1.21× and bytes 1.05–1.25×; evaluation after optimization 0.68–0.96× (was 1.31–1.78×) | exact at depth 10–14; §5.27 |

### 3.5 Light levels and beams

| Change | Metric | Before → after | Fed into |
|---|---|---|---|
| L1 ray tubes (`77bed0a`) | RMS against the analytic f/40 disc | binning 22.05 % → tubes 0.53 % (42× quieter) | L2, L3 |
| L1 | tube map against a 1e-5-ray binning | 0.0185 % RMS | the tube estimator's floor |
| L1 | estimate cost | 27.7 % of a 3-surface trace (target ≤ 10 % missed) | L2's parallel raster |
| L2 parallel raster (`6ab62ca`) | raster share of trace time | 27.1 % → 10.0 % at 32 threads (15.6 % at 1) | target met, bit-identical across threads |
| L2 uncertainty (`6ab62ca`) | Gaussian convergence slope | raw 1.983 → corrected 3.181 | accuracy target at 70 % closure, met at 86.7 % |
| L2 | uncertainty cost | +25.4 % of trace time at 32 threads | recorded, opt-in |
| M1 beams (`404b4d6`) | 2-D plate against roulette | 535× (worker, shared machine) / 1048.8× (measured 2026-12-13) | M1b |
| M1 | 8-facet / 40-facet / 40-mirror | 21.8× / 12.5× / 9.8× (worker); 31.1× / 17.4× / 20.8× (measured 2026-12-13) | M1b |
| M1 slab fast path (`404b4d6`) | plate propagation | 2.39× (worker) / 1.71–1.75× (measured 2026-12-13) | plate fixtures |
| M1b `Auto` (`af2044c`) | 40-facet array | 0.7× (Geometry) → 0.57× of unmerged, 41 ms against 71 ms | made `Auto` the default |
| M1b `Auto` | 2-D plate | 1510× (M1b) → 1741× | the 100× target met on plates |
| M1b `Auto` default (`af2044c`) | tests that compare against M1 | beam tests start from `m1_config()` (`MergePolicy::None`); L3's interior-cell test does the same (`971810e`) | the default cannot serve as its own reference |
| L3 path key (`0c3a228`) | waveguide trace cost | +2.42 % (8-facet 64×64 map), +3.59 % (2-D plate 64×64), +0.68 % (8-facet roulette 50 k) → −0.49 % / −0.12 % / +0.68 % after the `SceneSurface::is_regional` skip and `Interaction::interact_with_region` | every deterministic waveguide trace, at no measurable cost |
| L3 tube map (`0c3a228`) | map cost, 64×64 facet array | 7.07 % of trace at 32 threads; 1.93 % at 1 | L3 accepted; bit-identical across 1/4/8 threads |
| L3 confidence interval (`0c3a228`, re-measured) | cells inside the 95 % CI, curved plate + point source | 93.8 % at 20 batches with z = 1.96 (theoretical 93.5 %) → 95.31 % at 100 batches (94.92 % on z); 94.62 % (94.44 %) with the seeds since 0.2.1 | the coverage assertion now uses the t quantile |
| L4 differentials (`11c9f60`) | singlet against `RayTubes`, 268 interior cells | 0.0884 % RMS / 0.1811 % max with the Gaussian kernel; 0.9924 / 1.9319 % with Epanechnikov (192 cells) | the stochastic estimator; Gaussian became the default |
| L4 differentials | planar cascade against M1 beams, 400 interior cells | 0.0000 % (total energy also 0.0000 %) | exact where the scene is plane, with no source topology to keep |
| L4 differentials | roulette against a 10⁷-ray binned reference | 96.0 % energy (48/50) and 94.0 % interior-cell (1 034/1 100) 95 % t-CI coverage | the confidence interval is calibrated, not just the map |
| L5 adaptive KDE (`e69cf62`) | Gaussian peak error at 10² / 10³ / 10⁴ / 10⁵ hits | 15.3 / 6.7 / 2.8 / 2.0 % (k-NN) and 14.6 / 6.5 / 2.5 / 1.7 % (Abramson) against one global bandwidth's 33 / 17 / 7 % | the first estimator that needs neither topology nor differentials |
| L5 progressive (`e69cf62`) | peak bias as passes accumulate | −9.89 % ± 0.25 % at 1 pass → −1.97 % ± 0.08 % at 1 024, against −1.93 % predicted from the shrink sequence | the asymptotic rate is the predicted one |
| L5 sharp edges (`e69cf62`) | flat-top bore leakage, L2 fixture | 43.3 % peak / 26.7 % mean (Abramson), 57.0 / 46.0 % (k-NN), against 0.0 % for tubes and 7.8 % peak / 0.49 % mean for differentials | a KDE cannot close a bore it has no topology for; route those scenes elsewhere |
| L5 cost (`e69cf62`) | map at 10⁵ hits | binning 1.30 ms, differentials 2.73, tubes 5.13, Abramson 13.83, k-NN 24.10 | the price of an estimator that needs nothing from the trace |
| M1c re-weighting (`a754dce`) | one design's evaluation after the trace, 40-facet array | `29.4 ms` for a retrace → `0.0051 ms` scalar and `0.0858 ms` polarized (`1e-4`) | the design-search case M1b's merging could not reach |
| M1c transport (`a754dce`) | 2×2 coherency against 4×4 Mueller on the same trie | 3.04× / 3.19× faster at `1e-4` / `1e-6` with bit-identical Stokes | the transport choice inside the estimator |
| M1c prefix cache (`a754dce`) | cached pruned trie against an uncached per-leaf walk | 14.48× at `1e-4` and 15.74× at `1e-6`, once the per-call `j_mats` allocation was removed | what the reusable workspace bought — and the first version lost without it |
| M1c spectral (`a754dce`) | 64 `EqualPower` wavelengths on a non-dispersive scene | one shared `29.43 ms` trace serves all 64 wavelengths, evaluated in `0.7097 ms`; a per-wavelength rule traces 64 times, and that cost is not measured | colour queries inside a design search |
| M1c mirror guard (`707f6e6`) | re-weighting the mirrored and roof pentaprisms against a full polarized retrace | `0.9996` relative wrong → `3.5e-16` and `1.0e-15`; every existing M1c number bit-for-bit unchanged | any pentaprism or roof scene fed to the estimator |

### 3.6 What each block unblocked, and what it blocked

- **J1a's packet kernel** is the hinge of the second half of the project. It
  made the analyses cheap (2.0–2.5×), gave K4 its fast path, and made K5's
  Python layer a binding exercise rather than a re-implementation. It is also
  the only route the plan records to seq polarized ≤ 1.35×, and that target is
  still open.
- **K1's unbiased cutoff** was a prerequisite for honest verdicts downstream:
  before it, no roulette target below about 0.5 % could be reached, so J3's and
  J2's go/no-go rows would have measured the cutoff, not the sampler.
- **M1's exact beams** made M1b possible and gave L3 a reference to validate
  against. It did not replace roulette: on curved or freeform plates, and with
  a finite source, beams do not apply and the ray path stays.
- **L1/L2 tubes** replaced binning for deterministic grid sources and, by
  removing sampling noise, removed the batch structure that uniformity needed.
  L3 carried the same estimator into the waveguide, where the sheets come from
  the path key. The stochastic case L1–L3 left open is what L4 and L5 answer,
  and each answers a different half of it: L4 takes the footprint from the ray
  itself and is exact on the plane and quiet at 0.0884 % against the tubes, but
  it needs the tracer to carry the differential and it refuses an interaction it
  cannot transport; L5 takes the bandwidth from the hits and needs nothing from
  the trace at all, at 2.1–2.7× better peak error than a fixed bandwidth and at
  2.7–8.8× the cost of differentials or tubes at 10⁵ hits. Neither closes a
  sharp edge, which is why tubes stayed the answer for a grid source.
- **M1b's merging** worked on plates and failed structurally on the reflective
  facet arrays. That failure is what M1c (re-weighting) and M2/M3 (control
  variates, weight windows) were for. M2 and M3 are now built: M2 pays when one
  control map serves many runs (1.47× faster to 0.2 % RMS including the build,
  29.5× excluding it) and M3 is the only stochastic method that reaches 1 % on
  the 2-D facet array within 10⁵ rays. M1c is built too (`a754dce`): one trace,
  then 0.0051 ms per scalar design and 0.0858 ms per polarized one on the
  40-facet array, both exact against a retrace to `< 1e-12`. What it does not do
  is make a default `Auto` result re-weightable — that is a merge-policy choice
  (`Signature`, or `Auto { preserve_signature: true }`), not a gap.
- **The roof prisms fed back into the transport**, which is where their value
  beyond the geometry is. A pentaprism needs a mirror wall, so `WallBehaviour`
  grew one (`plate.rs`), and writing the wall exposed a real defect in
  `taffeta-core`: an uncoated ideal mirror between two different media was given
  a glass–air window's Fresnel amplitudes, about 2 % of the power at 22.5°
  (`42c5261`). M1c's estimator carried the same guard, and fixing it there
  (`707f6e6`) moved re-weighting the mirrored pentaprism from `0.9996` relative
  wrong to `3.5e-16` — while every existing M1c number stayed bit-for-bit what
  it was. A feature that has to name a mirror is what made both visible.
- **The roof prisms are what P1–P4 now measure.** The pupil split, the ridge
  width, a P-coating stack and the compound solids are all specified against the
  solids this branch built, and none of them is started; §§6 and the plan's
  "After the roof prisms" section carry them. Ridge-edge diffraction stays out of
  scope by construction: a plane-facet solid does not diffract.
- **The `Auto` default narrowed what a test may use as its reference.** Merging
  dissolves the internal edges of overlapping beams, so anything that checks
  agreement *at* an edge — the M1 comparison tests, and L3's interior-cell
  selection — has to pin `MergePolicy::None`. `971810e` is that fix for L3.
- **`codegen-units = 1` and LTO** were both measured and rejected, which closed
  the build-settings line: the remaining wins were PGO and `x86-64-v3`, kept
  out of the default profile so that phase-to-phase numbers stay comparable.
- **J2's no-go** closed the RQMC-on-roulette line and redirected the same
  generator (K2) to the problems where J2b measured a real gain.
- **The deterministic tree is still fastest on the planar scenes**, and M3's own
  acceptance tables say so: 14.0 / 1.6 / 2.4 ms deterministic against 15.7 /
  54.9 / 13.0 ms for the best stochastic row (40 facets / 2-D facets / 2-D
  plate). The plan's "which method when" rule follows from that.

### 3.7 Correctness: the `Frame` bug

A wrong answer had been in `taffeta-core` since `86e7533` (2026-12-11), and the
prism builder's −z end was the first thing in the tree to take it.

| Change | Metric | Before → after | Fed into |
|---|---|---|---|
| `is_unrotated` read slot 0 of a `(i, j, k, w)` quaternion (`d268281`) | placement of a frame built from an exact 180° about x | the rotation was skipped for every point and direction of such a frame → it is applied | the prism's −z end; `FacetSpec::frame` (`plate.rs`) was the only exposed caller on `main` |
| The same fix, with `to_local_point`'s sign | waveguide suite | 16 tests fail against the half-turn fix alone → all pass once the fast path subtracts the origin | the whole waveguide suite, and every translation-only frame |
| The same fix | the translation-only fast path | never taken for the identity → taken | every translation-only frame |

The scope is narrow and §7 records it: `Frame::looking_along(p, −z)` was not
affected, because `from_axis_angle(x, π)` stores `(1, 0, 0, 6.1e-17)` and the
w slot is not exactly zero. The bug needed a frame built from an *exact* matrix.

### 3.8 First-version defects, and what caught them

Four defects were found in the L4 and L5 branches after their own gates had
passed, and three of them were silent: no test failed, no value was NaN, no
ledger was out of balance. The hero and colour branches added seven more, and
the shape of the failure was the same: five were silent, and none of the seven
was found by a test that was already in place. What found them was a drift
guard, a comparison against a reference independent of the code under test, or
a review asking what a number measured. The viewer-colour, M1c and roof branches
added ten more rows below: seven of those were silent, and again none of the ten
was found by a test already in place — what found them was a 3-D field oracle
written against the solid's own planes, a review doing the arithmetic on a
textbook ratio, an ablation table whose two rows contradicted each other, and the
owner reading a colour map that was really a luminance map. The coating-side,
re-weighting and detector-Stokes work added six more rows: all were silent until
a fixture or an audit compared the code with an independent reference.

| Defect | Metric it corrupted | Before → after | Caught by |
|---|---|---|---|
| `ThinLens` differentials passed through with no `−dp/f` term (`11c9f60`) | the footprint of every ray through a thin lens | a footprint that looked like a footprint and was wrong → exact local tangent transport, `< 1e-9` on `dp` and `< 1e-10` on `dd` against whole-ray finite differences | the review asking what happens at a lens, which has no shape operator |
| Any other direction-changing `Transmitted` interaction (`11c9f60`) | the same, for every interaction still to come | silently passed through → `valid = false`, counted in `invalid_rays` / `invalid_energy`, warned about and not splatted | the same review: refuse rather than guess |
| `Tracer.with_differentials()`'s flat 1 mm² (`e69cf62`) | the absolute level of every Python map built with footprints | a plausible wrong irradiance → the area from `SourceGrid.pupil`, or `ValueError` on a raw ray batch | the review, reading the constructor's default |
| `h_i ∝ d_k` in the first k-NN rule (`e69cf62`) | the 10⁴-hit peak | +8.8 % overshoot from the clustering feedback → 2.83 % with the RMS neighbour distance and square-root damping | the Gaussian target table, which the un-damped rule missed |
| A pseudo-random uniform baseline for the hero sampler (`092b8c5`) | the sample count hero claims to save | "beats uniform by >256× samples" → 3–4× against uniform and ~2× against single-λ with the product density under Sobol; ~59× only against pseudo-random | the review asking which sampler the baseline used |
| `delta_e00_rms` as the difference of two ΔE00-to-white values (`092b8c5`) | the equal-time variance claim | `13.17×` → `9.32×` with true per-cell ΔE00 between estimate and reference | the review asking what the difference measures: a ΔE00 to white is not a colour error between two maps |
| 0.1 nm product grid with no source knots (`092b8c5`) | the XYZ of every narrow-line source | a `0.05 nm` laser line resolved on the wrong spacing → `<1e-6` against `lines_to_xyz` once the source's knots are merged in, with zero-guard knots around disjoint lines | the narrow-line fixture against `lines_to_xyz` |
| `HeroDetectorHit::inv_pdf` offered as a weight (`092b8c5`) | every companion's contribution | a per-sample `1/p` that an accumulation could multiply in a second time, silent on a smooth scene → documented diagnostic-only; `weights` already carry `S / (N p)` | the review reading the hit against the estimator |
| The Jones launch basis taken at launch (`092b8c5`) | the field of every polarized hero hit | `trace.rs` resolves `JonesVector::to_field` in the first hit's own `(ŝ, p̂_in)` plane of incidence; the hero loop resolved it in `launch_basis(&ray.direction)` before the first hit, reading `0.04778` against `0.04125` on the oblique `facet_array` launch → `<1e-12` on all four fixtures once deferred | the monochromatic drift guard, which is the only test that compares the hero loop against `Tracer::trace` |
| A reference of Nearest on Nearest's own rays (`5980505`) | the whole sharp-edge bias table | `0.0000` by construction → `0.0054` on a cell wall and `0.1061` mid-cell for Nearest, and `2.10` of CIC edge bias on a wall against `0.024` mid-cell | the review noticing that the reference was the estimator under test |
| Benchmark pupil axes `half_x 1.5 / half_y 0.4` with `dir = +x, up = +y` (`5980505`) | every number in the cascade table | `axis_u = dir × up = +z` put `±1.5 mm` across the `2.0 mm` slab thickness, reading a `55.6` ΔE00 mismatch against `BeamLaunch` → `0.4 / 1.5` aligns the geometries and reads `0.1400` CIC and `0.0123` M1 | the `55.6` ΔE00 mismatch itself, which was the benchmark's geometry and not the engine's |
| One-sided topology check in M1c (`a754dce`) | the delivered map of a design that adds a branch nothing traced | transmission added to a TIR or an opaque query was refused, but reflection added where no reflected branch existed — the cascade's `R = 0` slab faces — was not, so those paths silently vanished, and the scalar table ignored event keys it did not hold → both directions refused in both modes, above `1e-12` | the review asking which direction the check covered |
| Culled paths dropped with no accounting (`a754dce`) | the confidence in every re-weighted design | paths cut by `energy_cutoff`, `max_depth` or `max_interactions` were discarded, so a design that amplified a culled ghost had nothing between it and the answer → every cut point kept as a terminal `CutLeaf` and `culled_power_bound` reported on every evaluation, which covered the difference from a cutoff-0 retrace on every design tested at `1e-4` and `1e-6` | the review noting that the discarded paths are exactly the ones a new coating can amplify |
| Exactness proven on the 8-facet array, the speed quoted on the 40-facet array (`a754dce`) | the scope of the `< 1e-12` claim | the agreement table described one scene and the timing table another → `< 1e-12` on the 40-facet array for 6 states × 3 designs | the review reading the two tables against each other |
| A fresh `j_mats` allocation on every `evaluate` call (`a754dce`) | the prefix cache's reason to exist | the cached path read 0.0618 ms against 0.0517 ms for the uncached walk, so the cache lost → a reusable `PolarizedReweightWorkspace`, thread-local inside `evaluate` and `evaluate_mueller`, and the cache now wins by 14.48× at `1e-4` and 15.74× at `1e-6` (median of 15 runs) | the ablation table, whose two rows were in the wrong order |
| The roof's polarization checked by loss and DOP only (`2bd2ae7`) | every polarization claim about a roof | a test of loss and degree of polarization passes for a field with the wrong phase, and "no closed form" was a statement about face pairs → the exit **field** compared with a 3-D Jones oracle component by component: `1.2e-15` over five states and both roof orders, `1.4e-15` on the roof pentaprism's pair, Stokes in the exit pair to `8.9e-16`, no global phase left free | the review asking what the field does, not what the Stokes pair does |
| A test pinning `√2/3` against an unverified textbook `6nε` (`2bd2ae7`) | the ridge-angle error claim | the reconciliation did not hold arithmetically: `4√2 ≈ 5.657` against `6` → the comparison was dropped and the oracle-derived `n·√2·sin(2ε)` kept, which the trace follows to `6.5e-8` relative at 1′, 10″ and 30″ | the review doing the arithmetic |
| The roof pentaprism's `det = −1` exercised only in the section plane (`2bd2ae7`) | the flip the roof exists for | in-section directions see `diag(1, 1, −1)` as the identity, so the test could not fail → the full 3×3 map measured out of plane for both roof orders: `3.7e-14` against the oracle, `det = −1` to `4e-14`, the map equal to `R(90°)·S` | the review noting where the probe directions lay |
| An uncoated ideal mirror between two different media given a window's amplitudes (`42c5261`) | every polarized trace through a mirrored prism face | Fresnel's `r` for a glass–air window instead of the mirror's own weight — 2 % of the power at 22.5°, `0.0199` delivered of a `0.9578` beam → the branch's own `√weight`, pinned to `1e-16`; the existing test used equal indices, where `r = 0` and a zero-power guard returned the ideal answer | the 3-D oracle, which disagreed on the one face no test covered |
| The same defect in M1c's `normalize_channel_pair` (`707f6e6`) | every re-weighted design on a mirrored face | the mirrored pentaprism `0.9996` relative out — its delivered map `2.6e-4` of the retrace's (`2.4e3` low, two mirrors each given a window's reflection) and the roofed part `2.7e-2` of it → `3.5e-16` and `1.0e-15` against a full polarized retrace, and a design aimed at an uncoated mirror refused by name | the roof review's follow-up list; the first pass left it open on purpose and the coordinator sent it back, the only row here caught by a person rather than by a test or a table |
| The first ΔE00 view dominated by lightness (`a272d66`) | the chroma the colour dashboard exists to show | every cell compared with the white at the scene's luminance, so a cascade spanning about 40× in Y read 48.7 of full ΔE00 against a 0.0031 Δu′v′ → the default compares each cell with the white scaled to that cell's Y, chroma only, reading 3.89 with the lightness difference zero by construction | the owner's read of the first dashboard: the map was the luminance map again |
| The in-coupling interface media were swapped (`bd4f01d`) | every traced facet-array number | a design momentum of `1.40` arrived at `1.3507252762758684` (50.56° against 53.13°) because the prism sat on the front; swapped to plate front / prism back → `1.3999999999999997` over five launch rays; grade `20 → 50 nm` became `30 → 60 nm`, delivered `0.4970 → 0.5270` | the ignored `the_interface_refracts_the_launch_onto_the_guided_beam` un-ignored and failing |
| An in-coupling launch allowed when `g·a ≥ 0` (`d5b98f6`) | every tilted prism bench | equal indices, 60° wedge, 53.13° design: the solver returned the guided ray unchanged with `g·a ≈ +0.1196`, so a back-side launch could not hit the face → tilt range and crossing into the plate validated on every edge | the audit checking `launch` against the face normal |
| Tensor-grid deterministic reference for polarized H2 (`d5b98f6`) | the H2 differential reference's convergence | 16² read `0.146107`, 32² dipped to `0.127285`, 64² `0.137028`, 128² `0.137057`, while all-detector barely moved; raw in-box dipped with spreading off → 16,384 fixed Sobol points with scaled cutoff read `0.135580` against roulette `0.137300 ± 0.001287` | the audit sweeping differential and raw maps together |
| Scalar table applied the first observed weight to every incidence (`d5b98f6`, fixed `acb5f6b`) | scalar re-weighting of any path meeting one key at two angles | depth 12–14 cell errors `1.70e-6`, `1.70e-6`, `2.42e-6`; a depth-12 beam reconstructed `5.203704853e-5` against traced `5.544423719e-5` → incidence cosine and side per query, depth 14 errors `1.73e-18` (None) and `3.64e-17` (Signature); conflicting delivered queries refused by name | the audit comparing table power against a full retrace by depth |
| Detector Stokes summed in each hit's incidence basis (`d5b98f6`, fixed `acb5f6b`) | every eyebox Stokes map mixing normal and oblique hits | the same y field read `(0.5, −0.5, 0, 0)` at normal and `(0.5, +0.5, 0, 0)` at oblique; the old deposit gave `(1, 0, 0, 0)` instead of `(1, −1, 0, 0)`; Python S1 deficit `0.000237369886` → transport to detector x/y before summing restores `(1, −1, 0, 0)` and `S1 = -S0`; `736a146` rotates with a cached 2×2 basis matrix | the audit's two-ray probe; Python facet test |
| The old film grade read "worse than doing nothing" (`d5b98f6`) | the film-grade justification | old `20 → 50 nm` min/max `0.314748` beats old flat-50 `0.206266`; it loses on nine-point (`0.314748` against `0.502444`) → comparison narrowed to min/max at equal mean film thickness, nine-point floors kept separate | the audit re-running the old fixture |

The thread is the one §3.7 records too: the gates were green. L4's Coddington
check, its finite-difference table and its tube comparison all passed with the
ThinLens hole in them, because none of those fixtures contains a thin lens. L5's
single-seed 64-pass table was not wrong either — it was un-averaged, and
`map.peak()` at one pass reads the maximum over cells, which is an order
statistic, not the bias. Hero's two withdrawn claims are the same lesson one
level up: the sampler was never the broken part. A baseline drawn from the wrong
generator and a colour error measured against white are both plausible numbers
that survive every test the branch had, because no test compares the *claim*
against a fair experiment. The drift guard and the closed-form edge reference are
what that looks like when it is in place: one compares the new loop against the
old to `1e-12`, the other removes the estimator from its own reference.

## 4. Solution paths

For each major problem: the alternatives that were tried, the measurement that
separated them, and why the winner won.

### 4.1 Roulette sampling: plain draw vs eyebox-aware vs guided vs RQMC

| Alternative | What it does | Best measured result | Verdict |
|---|---|---|---|
| Deterministic tree | follow every branch above the cutoff | 40 mirrors: 1 425 interactions/ray, 1.16 ms; 40 facets: 1 % at 1e-7 costs 14.8 ms | the reference; wins wherever the tree stays small |
| Plain roulette | draw survivors with a fixed probability | 2-D expander: 423 ms for 1 % RMS | idle at shallow depths |
| Eyebox-aware look-ahead (C1/E2, `4b848a5`) | draw only branches whose contribution is undetermined | 0.028× the plain draw's time at equal error (deep plate); 1/78 on the 2-D expander; on the returning-fold plate 1.4× *faster* than the deterministic trace | **default** (`RouletteSampling::EyeboxAware`) |
| Guided (J3, `cb03ec9`) | learn per-(surface, branch, incidence) survival from a pilot pass, re-weight by the probability used | 40 facets 26.1 ms against deterministic 13.4 ms; 2-D 9 433 rays against the look-ahead's 9 351 (11 % faster in wall time); fold 3 539 against 3 150 | **missed all three targets**; opt-in only |
| RQMC on the draws (J2, `ce11a85`) | Owen-scrambled Sobol for the first 8 roulette decisions | 1.09× / 1.20× / 0.96× fewer rays against a ≥ 1.5× bar; variance slope still near MC | **no-go**; code kept on `experiment/j2-rqmc` |
| Sobol on sources and MTF (K2/K3/K4) | scramble the *continuous* dimensions instead | 18.5× fewer rays (source, deterministic; 20.5× before 2026-12-25), 128× (MTF on axis) | **adopted**: `Sequence::Sobol` defaults for the new source, `PupilPattern::Sobol` for MTF/spots |
| Weight windows (M3, `1e3dcee`) | keep the expected contribution inside a window: roulette below it, splitting above it, from an adjoint importance | 400–464 rays to 1 % on the 40-facet array against J3's 1 589; see §4.12 | **adopted as a second tier**, opt-in through `Tracer::with_weight_window` |

Why the winner won: the waveguide tree is bounded by the *geometry*, not by the
cutoff. §16.6 of the waveguide report turns this into one inequality — at a
1 % target, ten-fold needs N(c·) ≥ 7.9e5 hits per ray at 80 mm, where the best
plate offers 1.15e5. The look-ahead only removes work the tree has already
decided, so it cannot beat the deterministic trace when the tree is small, and
it does beat it where the tree explodes. RQMC's advantage fades at this path
depth, which is what J2 measured and J2b then explained (J2b found the gain
concentrated in the *continuous* dimensions: 5-D source and geometric MTF).

### 4.2 The light-level estimator: binning vs tubes vs differentials vs KDE

| Alternative | Status | Evidence |
|---|---|---|
| Binning (CloudInCell) | kept as the reference and fallback, moved behind `Estimator` | 22.05 % RMS at 397 rays on the f/40 disc; smears a bore to 2.5 % of the flat-top intensity at ~10 rays/cell |
| Ray tubes from source topology | **default for grid sources** | 0.53 % RMS at 397 rays; 0.0185 % against a 1e-5-ray binning; the bore stays exactly 0.0 |
| Tubes with a curvature uncertainty (L2) | adopted, opt-in (`compute_uncertainty`) | closes 86.7 / 96.0 / 99.6 / 99.9 % of the Gaussian peak error at h = 0.75 / 0.375 / 0.1875 / 0.09375 mm; slope 1.983 → 3.181 |
| Ray differentials (L4, `11c9f60`) | **built, opt-in, needs the tracer to carry it** | 0.0884 % RMS against tubes on the singlet, `0.0000 %` against M1 beams on the plane, 96.0 / 94.0 % CI coverage under roulette; 1.29× (seq) and 1.13× (waveguide) with it on (§4.14) |
| Adaptive KDE (L5, `e69cf62`) | **built, for scattered hits with no topology** | 15.3 / 6.7 / 2.8 / 2.0 % peak error at 10²…10⁵ hits against one global bandwidth's 33 / 17 / 7 %, but 43–57 % bore leakage where tubes leak 0.0 % (§4.15) |

Why tubes won: a ray carries no area, but a *source* grid does have topology.
Taking tubes from the source (never from triangulating hits) is what keeps
holes, bores and vignetted gaps dark, and it is what lets the estimator be
linear inside a tube and exactly integrable. The other two rows are the answer
for the traces that have no grid behind them — a roulette survivor, an imported
hit list — where the choice is between a footprint the ray carries (§4.14) and a
bandwidth estimated from its neighbours (§4.15).

### 4.3 Beam merging (M1b): None vs Signature vs Geometry vs Auto

| Policy | What it does | 2-D plate | 40-mirror | 8-facet | 40-facet | Verdict |
|---|---|---|---|---|---|---|
| `None` | no merging, bit-identical to M1 | 0.383 ms (458 pieces) | 0.824 ms (85) | 9.693 ms (3 668) | 72.570 ms (13 911) | the reference, and the default until `af2044c` |
| `Signature` | merge only beams with the same path signature | 0.900 ms (457) | 0.945 ms (84) | 28.563 ms (6 469) | 120.157 ms (20 705) | keeps M1c re-weighting exact; **more** pieces on the reflective arrays |
| `Geometry` | full overlay per (surface, side, direction class) | 0.321 ms (257) | 0.842 ms (85) | 87.180 ms (31 583) | 2 061.867 ms (512 657) | fastest on plates, **fragments** the reflective arrays |
| `Auto` (default) | exact-coincidence hashing plus a non-fragmenting trial overlay, with a per-piece cutoff | 0.331 ms (257), 1741× roulette | 0.828 ms (84) | 8.544 ms (3 172), 0.88× `None` | 41.242 ms (12 790), 0.57× `None` | **default** from `af2044c` |

All rows: measured 2026-12-13 at `af2044c` by running
`cargo test --release -p taffeta-waveguide --test beam m1b_merge_bench_and_profile`
with `-- --ignored --nocapture --test-threads=1`; the raw output is
[`results-data/raw/beam-m1b-merge-2026-12-13.txt`](results-data/raw/beam-m1b-merge-2026-12-13.txt). The peak piece count and the
fragmentation reason are in §5.4.

Why `Auto` won: `Geometry` merges beams that are merely *close*, and on a
facet array the ghost reflections are shifted by incommensurate amounts, so the
overlay shatters each strip into slivers — 512 657 pieces where the unmerged
count is 13 911, and 2.06 s against 72 ms. `Auto` merges only exactly
coincident footprints without an overlay (5 exact hits at 40 facets) and
accepts a partial overlay only when it provably does not fragment (51 accepted,
928 rejected). It never produced more pieces than `None` on any bench except
the 10-beam partial-mirror cascade, where the fixed worklist cost is 5 µs.

The default costs one thing, and the plan records it: a merged arrangement has
no per-piece `PathSignature`, so M1c's re-weighting cannot be read off a default
result. It starts from `Auto { preserve_signature: true }` or `None`, and
`BeamTracer::trace_scalar_reweight` uses `MergePolicy::Signature` by default —
which is also why `Signature` stayed in the list despite being slower on the
reflective arrays, and why the M1 comparison tests pin `m1_config()`.

### 4.4 The packet kernel: how to vectorise a trait-object tracer

| Alternative | Result | Decision |
|---|---|---|
| Vectorise the existing loop | impossible: `dyn Geometry` + `dyn Interaction` per surface cannot be vectorised | rejected before building |
| Compile the system into a flat program, four f64 lanes (`wide::f64x4`) | 3.22–3.26× scalar on the Cooke bundle | **adopted** |
| Plain `[f64; 4]` loops instead of `wide` | 1.28× slower than `wide::f64x4` | rejected |
| Fixed 3-step Newton under a convergence mask, scalar fallback for the rest | keeps 1e-12 and identical block reasons | adopted |
| Compile-refusal when a type reports a partial prescription | Forbes 0.99–1.00× — the refusal costs nothing | adopted as the safety valve |
| Eight lanes | not built; the default build has SSE2 (2 lanes), `pgo-v3.sh` has AVX2 (4 lanes) | open |

Why it won: the gain is bounded by lane width, and the plan says so — the
default build is SSE2, so the 3.2× is already close to the ceiling of two
2-lane halves, and the 5.47× under AVX2 is the four-lane version. Scalar stays
the reference and is never removed.

### 4.5 Build settings: LTO, `codegen-units`, `x86-64-v3`, PGO

| Alternative | Effect on the benches | Decision |
|---|---|---|
| `lto = "fat"` + `codegen-units = 1` (F1) | nothing beyond 2–3 % | **rejected** |
| `codegen-units = 1` alone (I1) | seq Cooke scalar 0.87× (slower by 13 %) | **rejected** |
| `x86-64-v3` (AVX2 + FMA) | waveguide +3–14 %, neutral elsewhere, 894/894 tests pass | local and bench builds only, via `scripts/pgo-v3.sh` |
| PGO trained on the normal test suite | +5–22 % on any x86-64 | local build recipe |
| B1 PGO for the wheel | one single-threaded slab workload measured +10.3 % on a shared Windows host | opt-in native build via `scripts/pgo-wheel.sh` with the baseline x86-64 target. [B1 wheel PGO report](pgo-wheel-report.md) |
| PGO + v3 | +18–34 % waveguide/facet array; facet array 1.34× | the local recipe |
| Adopting any of them in `[profile.release]` | would break phase-to-phase comparability | **rejected**: the default profile is untouched |

A side effect worth recording: under the PGO+v3 build the *scalar* Cooke bundle
runs at 1.00 M rays/s against 1.13 M on the default build, because the profiles
weight the packet path. A scalar-only benchmark on that build reads low.

### 4.6 Polarization: one answer per hit, and what the ratio actually costs

| Alternative | Result | Decision |
|---|---|---|
| Answer the interface twice per hit (Fresnel coating) | 15.1 of the 22 ns in `branch_amplitudes` | measured, then replaced |
| Fused `Coating::answer` door (H1) | 1 evaluation per coated hit; navette uncached 2× → 1.05× | adopted |
| Accumulate a 3×3 PRT per surface | 146 ns per surface | replaced by a carried 2×2 expanded once per ray (76 ns) |
| Accumulate a 2×2 without a matrix (G1) | 0.4 % — noise | rejected |
| Explicit amplitude request as a `Context` field (H1b) | thread-local scope removed, digests unchanged | adopted |
| Making the *ratio* the target on a Fresnel-only design | 1.46× in Phase H against a 1.40× Phase G session; interleaved A/B shows no change | the ratio target was the wrong instrument once scalar got faster; still open at ≤ 1.35× |

Why this matters: seq polarized/scalar *rose* in Phases E and F (1.50× →
1.86×) while both absolute numbers improved (scalar 543 k → 815 k rays/s,
polarized 361 k → 434 k). The ratio is a poor proxy for polarized cost when
scalar is being sped up at the same time; the plan records this and the owner
kept the target anyway, for the wheel's sake.

### 4.7 Materials and coatings architecture

| Alternative | Result | Decision |
|---|---|---|
| Own dispersion library | would duplicate a published, tested one | **rejected** |
| navette as the dispersion and TMM engine | Sellmeier/Cauchy/Herzberger/Conrady + AGF and refractiveindex.info loaders; against the tpt-ported reference TMM within 6e-16 | **adopted** |
| Layered coating solved exactly per hit | 10.6–12.8 µs per solve | too slow for tracing |
| Phase-aware LUT over (cos θ, λ) | 100 ns lookup (111×), error 2.5e-5–9.2e-5 at a 1e-4 target; later 105.7 ns after W12 | **adopted**, with the exact solve kept and tested |
| LUT with a bilinear phase blend at grazing | cannot reach a 1e-3 rad phase gate that includes cos θ = 0 | **bounded analytically** and reported as `target_met = false` |
| Global case-insensitive material keys | a SCHOTT `BAF2` and a crystal `BaF2` cannot coexist, last insert wins silently | **replaced** by catalogue-scoped lookup with ordered resolution and reported ties |

### 4.8 Format 1: five structural decisions

From `docs/format-1.md`, each of which had an alternative that lost:

| Decision | Alternative rejected | Why |
|---|---|---|
| Placement has one source of truth (relations), authored frames cross-checked as warnings | author every frame | two sources of truth drift, and the drift is invisible |
| A cemented doublet can be authored as two components or as one with a bond thickness, with the cement the single gap source | let the gap come from either | silent 10 µm discrepancies |
| Absorption is an *interaction*, not a coating property | express it as absorptance on a coating | keeps the ledger closed and the tracer's branch set finite |
| Apertures are 2-D shapes | CSG of primitives | 2-D is what drawings carry |
| Strict schemas with two named escape hatches | lenient parsing | a typo becomes a wrong optic, not an error |

Plus four traps closed in the ISO 10110 mapping (units, the radius double
count, power in nm next to radius in mm, mixed test areas) — see §5.6.

### 4.9 The exact-beam path: rays vs beams

| Alternative | Status | Evidence |
|---|---|---|
| Deterministic ray tree (`SourceGrid`) | the reference everywhere | matches beams to the edge-quantisation term, not to 1e-9 (§5.4) |
| Exact polygon beams (M1) | adopted for planar plates | ledgers ≤ 5.6e-16; 1048.8× roulette on the 2-D plate (measured 2026-12-13) |
| Beam merging per (face, k-vector) (M1b) | adopted with `Auto` | §4.3 |
| In-house Sutherland–Hodgman clipping for convex/convex | adopted | a few lines, no dependency |
| `i_overlay` for arrangements and non-convex grating regions | adopted | needed exactly where the in-house case ends |
| Full `Geometry` merging everywhere | **rejected** for reflective arrays | fragmentation, 512 657 pieces |
| `Auto` as the default *and* as a re-weighting source | **not usable together** | a merged arrangement has no per-piece signature; use `Auto { preserve_signature: true }` or `None` for `PathSignature::evaluate_power` |
| Stochastic roulette on the same plates | kept, and still the answer off the plane | M1 refuses a curved scene by name |

### 4.10 Light levels in the waveguide (L3): sheets from a path key

| Alternative | What it does | Best measured result | Verdict |
|---|---|---|---|
| Sheets from a recorded `PathRecord` | exact identity of every branch | recording costs an allocation per branched ray and is off by default (`TraceConfig::max_paths`) | **not used in the map**; kept as the reference the key is tested against |
| Sheets from an incremental 64-bit path key | one rotate–multiply–xor fold plus a SplitMix64 finaliser per interaction, over (surface, region, interaction, branch) | bijection against the recorded step sequences on the cascade and 8-facet array: no collisions, identical sequences share a key, ≥ 4 distinct paths asserted | **adopted** (`DetectorHit::path_key`) |
| A second classification pass to resolve the region per hit | simple; costs a lookup on every hit, regional or not | +2.42 % (8-facet 64×64 map) and +3.59 % (2-D plate) of the trace | **replaced** by `SceneSurface::is_regional` plus `Interaction::interact_with_region` in one scan: −0.49 % / −0.12 % |
| A temporary `cfg` switch for the A/B | how the path-key cost was measured | — | removed before the commit |
| Tube meshes from the pupil topology | square → rectangular, disc → hexapolar (6·rings² triangles), custom → Delaunay | asserted through `Eyebox::irradiance_map` | **adopted** |
| A 95 % CI from 20 batches with z = 1.96 | nominal 95 %, actually 93.5 % (df = 19) | measured 93.8 % — the error bar was wrong, not the map | **rejected**; 100 batches of 10⁵ rays and a t quantile give 95.31 % |
| M1 beams as the answer wherever they apply | exact on the plane | 1e-9 interior agreement with the tubes | kept for planar plates; the tubes carry what M1 refuses |

Why the key won: a detector hit has already walked its path, so sheet identity
costs one fold per interaction and no allocation, while a `PathRecord` costs an
allocation per branched ray — which is why recording is off by default. The key
is only usable if it is injective, which is what the bijection test asserts
against the recorded sequences, and it is only free if a surface that has no
sub-regions costs nothing, which is what `is_regional` buys: −0.49 % / −0.12 %
against +2.42 % / +3.59 %, with the roulette fixture unchanged at +0.68 %.
The coverage episode is the other half of the lesson: the first curved-plate
number said 93.8 %, and the map was fine — 20 batches under a normal quantile
cover 93.5 % by construction.

### 4.11 Control variates (M2): share the path, do not correlate two traces

| Alternative | What it does | Best measured result | Verdict |
|---|---|---|---|
| Trace the target and the control separately | the obvious way to form f − β·g | the two traces would not share branch choices, so almost none of the correlation survives | **rejected** |
| One path carrying both weights (shared-path CV) | polarized target `f` and scalar control `g` on the same intersections, coatings and draws, from one RNG stream | 149.8×/279.3× efficiency variance at equal rays (s/p), 43.1×/206.5× map RMS, 0.952× per-ray time | **adopted** (`trace_one_cv`, `trace_cv`, `trace_to_target_cv`, `trace_to_target_sampled_cv`) |
| Control expectation from M1 beams | exact per-cell expectation on a planar scene | matches the sampled control, and a mismatch is reported loudly | **adopted** (`ControlMap::from_beam_result`) |
| Control from L3 tubes or a deterministic trace | the scenes M1 refuses | the curved plate works where M1 errors | **adopted** (`from_irradiance_map`, `from_deterministic_trace`) |
| β = 1, a fixed β, or a pilot-optimal β per cell | three coefficient policies | pilot-optimal costs 8 batches, discarded before the estimate | all kept (`CvCoefficient`) |
| Common random numbers for pairs that cannot share a path | identical source points and per-ray seeds in both scenes | 1.2–2.1× on curved against planar, z = 0.51 over 256 seeds | **adopted as the second tier** (`trace_to_target_sampled_crn`) |
| A 50/50 defensive mixture on every draw | safest, and slower | — | kept only where `f = 0 < g` (Brewster's angle); 0.952× per-ray time overall |
| Fold the CV path into `trace_polarized_loop` | one loop to maintain | would put the second weight on the polarized hot path | **rejected**: a separate loop plus a bit-for-bit drift guard |

Why it won: the variance of a control variate is the variance of the
*difference*, and a difference is only small if both terms see the same
randomness. Sharing the path — one intersection, one coating answer, one
look-ahead query, one draw — leaves the two weights differing only by what
polarization changes, which is the 150×/279×. The drift guard is the price:
two loops that must agree bit for bit, checked over 196 cases, and it earned
that price by catching an RNG-order divergence. The variance ratios in this
document are the post-fix ones for that reason.

### 4.12 Weight windows (M3): ADRRS, and where the gain came from

| Alternative | What it does | Best measured result | Verdict |
|---|---|---|---|
| J3's learned survival alone, with no splitting | kill below the cutoff, never split | misses 1 % on the 2-D facet array at 99 989 rays (0 of 3 seeds) | the baseline the target is stated against |
| ADRRS with the exact M1 adjoint | one forward beam trace plus a reverse pass gives eyebox importance per (surface, side, direction class, region) | 3.97× / >18.7× / 5.91× fewer rays than J3 at 1 % | **adopted** (`BeamAdjointImportance`) |
| ADRRS with a learned J3 pilot | importance from a pilot table, for scenes M1 refuses | 3.42× / >42× / 5.09×, and the cheaper build (4.9 ms against 10.1 ms at 40 facets) | **adopted** (`GuideAdjointImportance`) |
| Splitting as the source of the gain | the paper's other half | mean and maximum splits per path are 1 on all three scenes; only the adversarial table fires (15.10 mean, 3 780 cap hits at `max_splits = 2`) | kept — it is exact and idle — but no measured gain comes from it |
| The paper's window size 5.0 | narrower window: more roulette, more root splits | no measurement recorded | 50.0 in code, with the reason in the constant's doc comment |
| Carrying the window in `TraceConfig` | one config to pass around | would stop `TraceConfig` being `Copy` | **rejected**: `Tracer::with_weight_window`, and the three touched test files reverted to zero diff |
| A runtime branch in the default loops | one code path | — | **rejected**: the window loops are compiled out behind a const generic and the default path stays bit-identical |
| Per-copy RNG from one shared stream | simple | results would depend on the split order | **rejected**: `Rng::split_seed(sample id, copy)`, with a thread-count-independence test |

Why it won: a weight window needs an importance. On a planar scene the exact
forward-plus-backprop adjoint costs 2.1–18.3 ms to build; where M1 refuses the
scene, or where the pilot is simply cheaper, a 64-ray J3 pilot costs 1.3–4.9 ms.
The splitting half turned out to be the part these scenes never use — the
importance is good enough that the guided chain stays inside the window — so the
measured gain is entirely roulette, and the deterministic tree still wins at a
loose target (14.0 / 1.6 / 2.4 ms against 15.7 / 54.9 / 13.0 ms).

### 4.13 The prism: a closed solid in the scene vs a row stack

| Alternative | Status | Evidence |
|---|---|---|
| A sequential row stack of tilted plates | **rejected** for a prism, deferred as a dispersing wedge | a row refracts through each surface in order; a prism's 45° face reflects by total internal reflection and the beam then leaves through a *third* face, so the folded path has no row order that does not cross itself, and the multiple bounces the faces really produce are branches |
| A prism-specific tracer | **rejected** | a plane facet with `Refractive` already gives Snell and the true critical angle; a second tracer would be a second definition of the same physics, and the ledger would have to be taught it |
| A closed solid of plane facets in the waveguide `Scene` | **adopted** | closed forms to 1e-9 in Rust and in Python — minimum deviation `2·asin(n·sin(A/2)) − A`, the 90° TIR turn, the Dove's parallel inverted exit — the ledger closing to 1e-12, and the face apertures tiling the solid corner for corner (every corner on exactly two faces) |
| `PrismSection` as pure 2-D geometry, no scene | **adopted** | the section needs no material and no scene, so a sequential builder can later take the same vertices and derive its coordinate breaks from them instead of defining each prism twice |

A slab is the section that happens to be a rectangle, and `SlabBuilder` already
built one out of plane facets, so the construction is the plate's with a polygon
instead of a rectangle: nothing in the tracer had to learn about prisms, and the
only new code is the section's geometry and the extrusion. What the row stack
keeps is the one thing the solid cannot give it — a sequential element's
coordinates and aberrations for a wedge traversed once — which is why the plan
defers the dispersing-wedge presets rather than claiming the solid replaces them.

### 4.14 Ray differentials (L4): what the ray carries, and where the code lives

| Alternative | What it does | Best measured result | Verdict |
|---|---|---|---|
| Binning, or tubes from the source topology | a cell histogram, or a mesh taken from the pupil | binning 22.05 % RMS on the f/40 disc; tubes 0.53 %, but only where a source grid exists | kept; neither serves a roulette survivor |
| A bandwidth estimated from the hits | L5 | 43–57 % leakage into a sharp bore against 0 % for tubes (§4.15) | complementary, not a replacement |
| Always-full 12-f64 differential, no kind branch | the simplest state to reason about | 21.65 ms `[21.17..21.98]` against 15.12 ms `[14.87..15.62]` for 200 k rays × 20 planar bounces | **rejected**: the reduced form is 1.43× faster |
| A 6-f64 launch state, promoted when the other pair becomes non-zero | `DifferentialKind::{Collimated, PointSource, Full}`, orientation parity, a `valid` flag | never promotes on a plate; promotes on the first curved surface or point-source transfer | **adopted** |
| Shape operators by central finite difference everywhere | no closed-form code per shape: the fallback is what any new surface gets for free | agrees with the analytic forms to 1e-7–1e-8 relative | kept as the fallback for a shape that has no closed form |
| Analytic Weingarten maps per shape | `S` with `dn = S·dp`, `S·n = 0`, `S = Sᵀ`, for conic, asphere (even and odd), biconic, toroidal, Forbes Qcon and Qbfs, XY polynomial | `‖S − Sᵀ‖ < 1e-13` and `‖S·n‖ < 1e-13` on all 12 built-in shapes | **adopted** |
| Pass an unknown `Transmitted` deflector through | one more direction-changing branch, ignored | a quietly wrong footprint that nothing downstream can see | **rejected**: `valid = false`, counted in `invalid_rays` / `invalid_energy`, warned about |
| Give `ThinLens` the same treatment | it is a direction-changing `Transmitted` like any other | the first version did, and lost the `−dp/f` term | **rejected**: exact local tangent map, `< 1e-9` on `dp` against whole-ray differences |
| Footprints on `DetectorHit`, every const-generic arm in `trace.rs` | one obvious layout, no separate module | +6–13 % on the off path, +6.8 % on the seq scalar trace | **rejected** |
| The same physics with the arms in their own codegen units and the footprints boxed | `differential.rs` and `trace_diff.rs`, an 8-byte `Option<Box<Vec<Footprint2D>>>` on `TraceResult`, `DetectorHit` and `LoopScratch` at their `main` layouts | 8 off-path workloads −17.5 … +3.2 % against `main`, all but one row overlapping | **adopted** |
| Epanechnikov as the default kernel | compact support, the cheapest splat | 0.9924 % RMS against the Gaussian's 0.0884 %: 1–3 % lattice ripple from its boundary slope | Gaussian default, Epanechnikov opt-in |

Why it won: a differential is the only estimator whose information comes from the
trace itself, so it survives where the source has no grid — a Sobol batch, a
roulette survivor, an M3 split. The 6-f64 launch state is what makes that
affordable: a collimated beam on flat faces never needs the direction pair, and
the promotion on the first curved surface costs one branch that almost never
takes. The layout row is the other half of the lesson, and it is the same one
Rust's CGU partitioning taught I1 and M3: the cost of a feature nobody uses is
not zero, it is whatever the compiler does to the code around it — here 48 bytes
on every `DetectorHit` and eight extra instantiations in the hot module. And the
refusal is a stance, not a gap: a differential that is *valid* across an
interaction it does not understand is worse than no differential at all, because
nothing downstream can tell. Refusing costs a count and a warning; guessing costs
a footprint that looks right.

### 4.15 Adaptive KDE (L5): a bandwidth per hit, and how not to reward clustering

| Alternative | What it does | Best measured result | Verdict |
|---|---|---|---|
| One global bandwidth (Silverman, opossum's rule) | `h = σ̂_eff N^(−1/6)` for every hit | 33 / 17 / 7 % peak low at 10² / 10³ / 10⁴ hits | the baseline, kept as `BandwidthRule::FixedSilverman` |
| The raw k-NN rule, `h_i ∝ d_k` | the textbook adaptive bandwidth | +8.8 % peak overshoot at 10⁴ hits: a dense cluster shrinks its own `d_k` and raises its own kernel height | **rejected** |
| RMS neighbour distance with square-root damping | `d_rms = √(2/k Σ d_j²)`, `h_i = h_0·clamp((d_rms/d_geom)^0.5, 0.25, 4.0)` | 2.83 % peak error and 1.73 % RMS at 10⁴ hits | **adopted** as `BandwidthRule::Knn` (`k = 16`, `scale = 1.40`) |
| Abramson's two-stage pilot-density rule | deposit to a pilot grid, blur by `h_0`, `h_i = h_0·clamp((g / f̃(x_i))^0.5, 0.25, 4.0)` | 2.51 % at 10⁴ hits, and 1.7–2.1× faster than k-NN at 10⁵–10⁶; adapts to energy, not just to count | **adopted** as `BandwidthRule::Abramson` |
| A hand-rolled k-d tree | control over build and query order | — | **rejected**: `kiddo 5.3.3` |
| kiddo with its default features | the obvious dependency line | about 30 crates: `tracing`, `tracing-subscriber`, `windows-sys`, `half`, `fixed`, `bytemuck`, `crunchy`, `lazy_static`, … | **rejected**: `default-features = false`, which leaves aligned-vec/equator, `array-init`, `sorted-vec`, `ordered-float`, `divrem` and `generator` (unconditional in kiddo) |
| Truncating and renormalising the kernel at the grid edge | in-grid energy is conserved exactly | the `ln 2 ≈ 0.693` edge-density limit, measured 0.7601 at the edge against 1.0 inside | kept as `BoundaryHandling::Renormalize` |
| Mirroring the kernel across the edge | one fold per out-of-grid index | 0.9864 at the edge against 1.0035 inside, no leakage | **adopted** as the default (`Reflect`) |
| Naive float accumulation | the obvious sum | drifts 1.91e-12 at 10⁵ hits, which trips the 1e-12 gate | **replaced** by Neumaier compensated sums, `< 1e-14` |
| Progressive passes averaged on one fixed grid | `s_{p+1}² = s_p²(p + α)/(p + 1)`, `α = 0.7` | −1.97 % ± 0.08 % after 1 024 passes against −1.93 % predicted by `bias₁ · mean(s_p²)` | **adopted** (`ProgressiveKde`, Knaus and Zwicker 2011) |
| Asking a KDE to draw a sharp edge | no topology, no footprint | 43–57 % peak leakage into a bore that tubes keep at 0.0 % | **not chased**; route those scenes to tubes or to differentials |

Why it won: L5 is the only estimator here that needs nothing from the trace — a
hit list is enough, in any order, with unequal weights — and that is exactly why
its limits are stated rather than papered over: every map sets
`peak_is_lower_bound` and carries the warning (§5.16). The bandwidth rule is
where the whole method lives, and the first rule was wrong in an instructive
way: rewarding local density rewards noise, because an upward Poisson
fluctuation shrinks `d_k` and raises the kernel splatted there. Damping the
ratio to a square root is what stops that feedback; Abramson's rule is the same
idea taken from a smoothed pilot instead of from the raw distance, which is why
it is the faster and the steadier of the two.

### 4.16 Hero wavelengths: which sampler carries a spectrum

Every number in this table is §5.18's, which carries the table it comes from and
the commit it belongs to.

| Alternative | What it does | Best measured result | Verdict |
|---|---|---|---|
| One wavelength per ray, drawn uniformly on 360–830 nm | the cheapest spectral sampler; knows neither the source nor the observer | `4.43e-4` xy RMSE at 256 Sobol rays and `3.27e-2` under pseudo-random; `~700–1 024` Sobol rays and `~2.23e7` pseudo bundles to reach `1e-4` | the baseline the hero figures are stated against |
| One wavelength per ray, drawn from the product density `S · (x̄ + ȳ + z̄)` | the same cost per ray, drawn where the source and the eye overlap | `2.16e-4` at 256 rays; `~512` rays to `1e-4` (`~2×` hero) and `~1.16e7` pseudo bundles (`~31×`) | kept: it is the density half of the win, and `HeroDensity::Color` is how a caller gets it |
| Four wavelengths per bundle, rotated through the product CDF, `DispersionPolicy::Split` | four companions share one path, one pupil point and one Sobol point, and separate only where the optics makes them | `7.71e-5` at `256×4`; equal-time per-cell ΔE00 FoM `9.32×` on the coated cascade (`1.39×` density × `6.71×` rotation), `8.12×` on the dispersive N-BK7 cascade, `3.77×` on the dispersive-entry prism | **adopted**, and the default for colour |
| Four wavelengths with `DispersionPolicy::Terminate` | pbrt's rule: drop three companions and weight the survivor ×N | `0.31×` on the N-BK7 cascade and `0.66×` on the prism at equal time, for `6.59 ms` per bundle against `8.81 ms` | kept for flux-only runs; **rejected for colour** |
| pbrt's `TerminateSecondary` at the branch choice | one rule, no branch analysis: the companions die on any material whose index is not constant, before the branch is picked | a waveguide is almost all reflections, so the gain would go at the first internal bounce; the cascade reads `4 == 4` terminations for four refraction events when only refraction separates | **rejected**: branch-aware — a reflection, a TIR and a partial mirror keep the companions, and only a dispersive refraction or a non-zero grating order separates them |
| The fixed Radziszewski visible density, as pbrt and Mitsuba use | one closed-form curve, no knowledge of the source | — (no separate measurement; it is the fallback for a source that is not spectral) | kept as `HeroDensity::VisibleFallback` |
| Deterministic M1 quadrature over an `EqualPower` set instead of sampling | no sampling noise at all, where the beam tracer accepts the scene | `0.0123` ΔE00 in `1.68 ms` at 64 λ on the cascade these rows are measured on (§5.19) | the right answer for a planar scene; hero is what a stochastic trace can do |
| Hero inside `trace.rs` behind a const generic | one hot loop and one layout instead of two | `trace.rs` 0 lines changed here; the off-path A/B reads `+1.82 %` scalar and `−1.05 %` polarized over 15 single-thread pairs, ranges overlapping | **rejected** in favour of a dedicated `hero.rs` module and its own CGU, held to the old loop by a drift test |
| Hero bundle width | `N = 4` by default | C1 measured `N = 2, 4, 8` on a common fixture | See [C1 coverage report](c1-coverage-report.md). |

Why it won: the product density and the rotation multiply, and both are needed.
The density is the `1.39×` and the four-wavelength rotation the `6.71×` of the
coated cascade's `9.32×` — a bundle that spends its four rays on wavelengths the
observer can see, at four different places in the source, and shares everything
else. The splitting
policy is the other half, and it is where Taffeta departs from pbrt: a reflection
does not depend on λ, so a waveguide, which is almost nothing but reflections,
keeps all four companions down the whole path and pays for the spectrum once, at
the detector. `Terminate` throws three of four away exactly where the path is
longest, which is why it reads `0.31×` and `0.66×` on the two dispersive
fixtures: it is not a cheaper way to get colour, it is a cheaper way to get flux.

The rows are also why the first comparison was misleading. Against a
pseudo-random uniform baseline hero is `~59×` cheaper, and that number is real —
it is the QMC gain (`~31×`) times the rotation; against the Sobol uniform
baseline a solver would actually ship beside it, the sampler saves `3–4×`, and
`~2×` over single-λ with the same product density. The fair table in §5.18 is
the one to quote, and the drift guard is what makes the module affordable: a
separate `hero.rs` is only safe if it is checked, every run, against the loop it
duplicates.

### 4.17 Colour per eyebox cell: which estimator, and which reference

Every number in this table is §5.19's, which carries the table it comes from and
the commit it belongs to.

| Alternative | What it does | Best measured result | Verdict |
|---|---|---|---|
| M1 deterministic quadrature, 64 `EqualPower` wavelengths | the beam tracer evaluated per wavelength: no spatial noise at all | `0.0123` ΔE00 in `1.68 ms` on the coated cascade and `1.4214` in `6.82 ms` on the dispersive plate, against `13.0575` at 16 λ | **adopted** wherever the beam tracer accepts the scene |
| Binned `Nearest` | every hit into the cell it lands in | `0.3866` on the cascade and `4.8684` on the plate; `0.0058` ΔE00 with the edge on a cell wall and `0.0628` mid-cell | kept: the only spatially unbiased stochastic estimator |
| Binned `CloudInCell` | a tent over the four nearest cells | `0.1400` and `2.0489`, 2.4–2.8× below Nearest's `0.3866` and `4.8684` on RMS error, and `0.0237` mid-cell against `0.0628`; but `2.10` ΔE00 of edge bias when a colour step lies on a cell wall | **adopted** for a smooth map; not for a step on a wall |
| Shared-bandwidth `KDE (Abramson)` | one bandwidth per hit from a smoothed pilot, the *same* bandwidth set for X, Y and Z | `2.1841` on the cascade and `1.8245` on the plate — the best stochastic estimator there — and `Δu′v′ ≤ 1e-3` at a pure luminance edge, at `1.58–4.72` ΔE00 of blur across a sharp step | **adopted** for a smooth dispersive gradient |
| `KDE (k-NN)` | the bandwidth from the k-th neighbour distance | `2.0526` and `1.9494`: slower than Abramson and no better here | kept as L5's rule; Abramson is the colour default |
| M1 at 16 `EqualPower` wavelengths | the same quadrature with four times fewer wavelengths | `13.0575` on the dispersive plate | **rejected**: a grating shifts the exit position continuously with λ, so 16 λ is not a reference at all |
| One bandwidth per channel | the obvious multi-channel KDE: smooth X, Y and Z with their own bandwidths | no separate measurement; the shared set is what the test pins (`Δu′v′ ≤ 1e-3`) | **rejected by construction**: three channels smoothed differently invent chroma at a luminance edge, where the eye is most sensitive to it |
| Per-batch point estimates, averaged | one map per batch, then an average of maps | biased on a functional as nonlinear as ΔE00 or u′v′ (finite-sample Jensen) | **rejected**: the estimate is taken on the pooled mean map, and only the spreads come from the batches |
| Analytical delta method for the nonlinear cells and the twelve summaries | CIEDE2000 derivatives per cell, and one derivation per summary metric | the jackknife agrees with the delta method on u′ and v′ to `<5 %`, and covers `93.4–94.8 %` | **adopted**: one leave-one-batch-out jackknife for every nonlinear cell and summary |
| The sharp-edge reference being Nearest on the same rays | no new code, and the table looked perfect | `0.0000` by construction | **rejected**: a closed-form reference, with the edge on a cell wall and mid-cell (§7 item 27) |

Why it won: there is no single winner, and the numbers say which is which.
`M1` wins outright on a planar scene, by an order of magnitude, and the only
reason it is not the answer everywhere is that the beam tracer refuses a curved
surface or a finite source. Among the stochastic estimators the map decides:
`Nearest` where a colour step lands on a cell wall, `CloudInCell` where it does
not, the shared-bandwidth KDE where the colour is a continuous gradient. The
edge table is the decisive one — the same four estimators, the same
`65,536 × 4` rays, and a change of alignment from `16` to `15` columns moves
Nearest by `20×` — which is why it took a second review to state them at all. And
the shared bandwidth is the choice that made a colour KDE possible: a KDE that
smooths each channel by its own rule turns a luminance edge into a chromatic one,
which is precisely the artefact a colour map exists to detect.

### 4.18 Viewer colour: which white, and what ΔE00 compares

Every number in this table is §5.22's or §5.19's, which carry the table it comes
from and the commit it belongs to.

| Alternative | What it does | Best measured result | Verdict |
|---|---|---|---|
| Full ΔE00 against one fixed white at the scene's luminance | CIEDE2000 with lightness, one reference for every cell | `48.7` maximum on the D65 cascade against a `0.0031` Δu′v′ maximum, because the lit cells span about 40× in Y | **rejected as the default**: the map repeated the luminance map |
| Chroma-only ΔE00, the white scaled to each cell's Y | fixes the comparison white per cell, so the lightness difference is zero by construction and the reference is that same matched white | `3.89` maximum on the same cascade; `de_chroma < 1e-9` across two cells of different Y while the full value there is `> 1` | **adopted** as the default, with the full ΔE00 kept as a toggle |
| Reference white: the source, D65, or the eyebox mean | one choice per map, a UI control | no separate measurement — **a gap**: only the D65 cascade is recorded with a threshold (all 192 lit cells within `0.004` Δu′v′) and the RGB-laser capture states none | all three available; the D65 cascade is the only one measured |
| Estimator per preset: `Nearest` for the reflective presets, the shared-bandwidth KDE for the dispersive slab, with CIC and 64-λ M1 offered on all four planar presets | §4.17's estimators, chosen by whether the colour has a step or a gradient | §5.19's numbers: Nearest `0.0058` ΔE00 with the step on a cell wall against `0.0628` mid-cell, CIC `0.0237` mid-cell, the KDE `1.58–4.72` across a step | **adopted** as the per-preset default |
| Hero on the UI thread, or on the background executor with cancellation | six scrambled Sobol batches of 1,024 launches, four wavelengths each, cancellation checked between 128-launch chunks | the cancellation test's run returns `None`; a completed run reports cell and summary uncertainties, and the window renders in `0.17` ms of mean CPU while it runs | **adopted**: the dashboard stays live during a trace |
| A hand-made ray-colour ramp, or `taffeta_color::wavelength_display_rgb` | constant-luminance desaturation toward D65, then the mode's peak normalization | D65 displays white within `1/255`; a 520 nm sample keeps Y to `1e-5` and moves toward white on the same u′v′ line to `1e-5` | replaced; the 380–780 nm legend samples the same function |
| Stay on `gpui-kit` 0.13, or move the native shell to `gpui` 0.2.2 with `gpui-component` 0.5.1 | `gpui-px` and `gpui-d3rs` 0.5.10 both need upstream `gpui` 0.2, and `gpui-kit` uses `gpui-pre` 0.3.16, whose element and window types are incompatible | `cargo tree -i gpui` shows one shared GPUI package for every widget and chart | the move, **by the owner's decision**; a decision, not a defect |
| A stock-GPUI window capture, or `xcap` 0.10.1 | `gpui-px`'s chart modules import GPUI unconditionally, so a GPUI-disabled build does not compile, and invalidation outside a rendered view failed | — | `xcap` captures the whole dashboard after it renders; the viewport readback still serves the layout screenshots |

Why it won: the dashboard's job is chroma, and the first version measured
brightness instead. A cascade's lit cells carry the same chromaticity over a
40× range of Y, so a ΔE00 that includes lightness is dominated by the range the
luminance map already shows; matched-white chroma-only reads `3.89` on a map
whose Δu′v′ maximum is `0.0031`, and the toggle keeps the full value for the case
where a cell's brightness is the question. The estimator choice then comes from
§4.17 unchanged, and the shell decision is the owner's: the charts want upstream
`gpui` 0.2, and agreeing to that costs the viewer its old shell, not the engine
anything.

### 4.19 M1c: trace once or retrace, and which table to build

Every number in this table is §5.20's, which carries the 15-run table it comes
from and the commit it belongs to.

| Alternative | What it does | Best measured result | Verdict |
|---|---|---|---|
| Retrace every design (`BeamTracer::trace`) | no new estimator; each design gets a fresh tree | `29.4 ms` to build the 40-facet table's geometry, against `0.0858 ms` to evaluate one design from it | the reference, and what the bound is checked against |
| Scalar monomial table (`ScalarReweightTable`) | beams merged by their sparse `(surface, region, branch)` exponent vector; a design is then a monomial per beam | `0.0051 ms` `[0.0050..0.0054]`, exact to `< 1e-12` against a retrace | **adopted** for scalar or power-only work, `196×` under the `< 1 ms` target |
| Polarized prefix trie on 2×2 coherency (`PolarizedReweightTable`) | ordered `(surface, region, cos θ, R_k)` prefixes, `J_i = diag(amp_s, amp_p)·R_i·J_parent`, then `C' = J C J†` | `0.0858 ms` at `1e-4` and `0.4691 ms` at `1e-6`; `< 1e-12` on 6 states × 3 designs | **adopted**: the polarized table is the default answer |
| 4×4 Mueller transport through the same trie | full Mueller matrices instead of the coherency matrix | `0.2513 ms` and `1.4538 ms` — **3.04× and 3.19× slower** with no accuracy gain | rejected |
| An uncached per-leaf walk instead of the prefix cache | every detector leaf walks its own path again | `1.2427 ms` and `7.3843 ms`; the cache is **14.48×** at `1e-4` and **15.74×** at `1e-6` faster | rejected; the first version lost this comparison, `0.0618` against `0.0517 ms`, to an allocation |
| One trace per wavelength whether the scene disperses or not | the simple spectral rule: N traces for N wavelengths | 64 λ: `222.34 ms` of building against `0.7097 ms` of evaluation | **rejected for a non-dispersive scene**: one shared trace (`traced_per_wavelength == false`), per-λ only where a grating or a dispersive glass separates the wavelengths |
| A default `Auto` merge result as the table's source | no second trace; the default result already exists | a merged arrangement has no per-piece `PathSignature`, so the table cannot be built at all | rejected: `MergePolicy::Signature` — which `trace_scalar_reweight` uses by default — `Auto { preserve_signature: true }`, or `None` |
| The re-weighted estimate as the final answer, with no bound | whatever the cutoff dropped is simply not counted | a design that amplifies a culled ghost reads low with nothing to show it; the depth-cut case carries a bound of `0.90` for a `7.6e-6` delivered difference | rejected: every evaluation reports `culled_power_bound`, and a bound above tolerance means retrace (§5.29) |

Why it won: a design search is one geometry and hundreds of coating sets, so the
trace is the expensive part and the answer is a function of amplitudes alone.
Splitting it that way is what buys the `0.0051` and `0.0858 ms` evaluations, and
the polarized half is what makes it usable at all: a real waveguide display is
polarized, and a monomial table cannot carry a Jones phase. The two structural
decisions inside the polarized table are the prefix cache — sharing the prefix of
every path instead of re-walking each leaf, `14.5–15.7×` once the allocation was
gone — and 2×2 coherency over 4×4 Mueller, `3.0–3.2×` faster with identical
Stokes. What the estimator refuses is as much a part of the method: a design that
adds a branch the trace did not take, a face with no stack to vary, and a bound
above tolerance all send the caller back to a retrace instead of returning a
plausible number.

### 4.20 Roof prisms and the pentaprism: a solid, a mirror, and an oracle

Every number in this table is §5.21's, which carries the test names and the
commit it belongs to.

| Alternative | What it does | Best measured result | Verdict |
|---|---|---|---|
| A row stack of tilted plates, in the sequential builder | §4.13's alternative: each surface in row order | a prism's 45° face reflects by TIR and the beam then leaves through a *third* face, so the folded path has no row order, and the multiple bounces the faces really produce are branches | rejected for a prism; the sequential dispersing-wedge presets stay deferred, as complements rather than alternatives |
| The prism builder's extruded section, unchanged | one section extruded along the extrusion axis | the pentaprism's five faces need a truncation that closure gives (`0.648848·L`), and a roof's ridge has to lie *in the section*, which an extrusion cannot hold | rejected for both; replaced by a convex solid of plane facets and `roof(face, ridge_angle_deg)` on it |
| `HalfSpace` intersection (`from_half_spaces`) | build the solid from its facets rather than from hand-computed corners | watertight shared vertices, per-face outward `+z`, Euler closes, volume by divergence `3.3e-16` relative, `10⁵` interior rays each meeting exactly one face | **adopted**; convex solids only, which is what every classical prism and every roof is |
| An ideal splitter coating (`IdealCoating::splitter(1.0)`) as the mirror | coatings already existed, and core documents a coating-free mirror as ideal | it leaves a zero-weight refracted branch and no amplitudes, and at 22.5° the face is far below the critical angle, so a polished face passes the beam instead of turning it | rejected: `WallBehaviour::Mirror`, an ideal reflector with no loss and a `√weight` polarization fallback |
| A 2×2 per-face Jones product, checked by loss and DOP | the cheap composition, in each face's own `(ŝ, p̂)` pair | the roof's two halves have antiparallel `ŝ`, so a pair of 2×2s does not compose; and a loss/DOP test passes for a field with the wrong phase | rejected: a 3-D field oracle with vector Snell and Householder reflections, matching the tracer's exit field component by component to `1.2e-15` |
| The textbook `6nε` ridge formula | a quoted small-angle figure, cheap to pin | it cannot say whether `ε` is the dihedral's or each face's, or which plane the split is measured in; the worker's `√2/3` reconciliation did not hold arithmetically (`4√2 ≈ 5.657` against `6`) | rejected; the derived `n·√2·sin(2ε)`, from the dihedral, which the trace follows to `6.5e-8` relative |
| A direction map from three nearly parallel probes | three probes within 1.1° of the axis, `B⁻¹C` | the map failed its orthonormality assertion for conditioning reasons, not physical ones | rejected: centred differences whose norm correction is exact for a linear map, measured over the whole cone |
| The roof pentaprism with its roof pair mirrored too | one builder rule for both reflector groups | the pair sits at 49.21°, 8° inside the critical angle, and reflects losslessly by TIR; the code mirrored only the flat reflector and the doc comment was wrong | **the code kept**: a mixed part as built, one silvered reflector at 22.5° and a polished roof pair, recorded as a limitation rather than smoothed over |
| Concave solids, built from vertices plus face loops | the general case, for a stepped or grooved solid | — **not built**: `from_half_spaces` is an intersection of half-spaces | deferred to P4 in the plan, with the validation scheme written down and no need yet |

Why it won: a reflecting prism is a solid whose faces are the optical surfaces, so
the model is the part. Once it is a watertight convex solid with a
`WallBehaviour` per face, the pentaprism's deviation comes out exact rather than
paraxial — the exit face is the entrance face carried by the same `R(90°)` the
two mirrors compose — and the roof becomes one builder call on a face. The oracle
is the other half of the decision: every closed form here is checked against a
walk of the solid's own planes, which is how a phase error that loss and DOP
could not see, and a mirror that had been given a window's amplitudes, both
surfaced. The textbook ratio lost to arithmetic, and that is the rule: a number
that cannot state its own geometry is not a reference.

### 4.21 Wide BVH: keep `obvhs` as an opt-in beside `Bvh`

Every number in this table is §5.23's.

| Alternative | What it does | Best measured result | Verdict |
|---|---|---|---|
| `LinearScan` | tests every surface | wins below 7 surfaces; `Bvh` is 2.05× faster at 56 and 420× at 10 006 | reference and fallback; crossover unchanged |
| `Bvh` default | binary BVH with front-to-back entry ordering | 1.2–1.4× slower than the wide tree above ~250 surfaces, but 3.2× faster than it on the 40-mirror cascade | **kept as the default**, because the crate's current scenes are 3–45 surfaces |
| `ObvhsBroadPhase` (`obvhs` 0.4.0, feature `obvhs`) | eight-wide compressed `f32` CWBVH, SSE traversal, same `surface_bounds` boxes | 1.2–1.4× faster than `Bvh` above ~250 surfaces, `36–44 %` cheaper query and `70 %` fewer candidates on slabs, half the memory; bit-identical answers | **kept as an option**, off by default; no surface-count threshold, because shape matters more than size |
| Hybrid wide walk with entry-distance child order | wide node test with the cascade's missing distance ordering | not built | deferred: the one experiment worth a second day |

Why it won: the wide tree is the better tree on a deep slab — smaller nodes,
fewer candidates, half the bytes — but its flat per-node cost and octant order
lose on the shallow, distance-ordered cascade the crate actually traces. A
feature flag keeps the measured win available for a future large facet array
without making today's default scene slower.

### 4.22 Coating side and the in-coupling interface

Every number in this table is §5.25's or §5.26's.

| Alternative | What it does | Best measured result | Verdict |
|---|---|---|---|
| Treat every stack as listed from the normal's own side | the old `FacetSpec` documentation | side-symmetric fixtures hid the error; an asymmetric lossy stack reflects differently from each side (`R` differs `0.030–0.048`) while power `T` agrees to `1.2e-15` | rejected: front is local `−z`; `CoatingSide` states the side explicitly |
| Flip the geometry to change a coating's side | rotate the surface frame | would move ids and frames | rejected: `Reversed` flips `front` in all four doors, `orient` returns the same `Arc` when sides agree |
| Keep `CouplingFace` as a builder option, or add a second interface face | a builder field and a coincident face | `attach` replaces the wall or fills an open-edge hole, keeps the wall's id and length, and a 5 × 5 launch grid sees one interface with no double hit | rejected: the prism is a part (`IncouplingPrism`), one interface, one way in |
| Keep prism front / plate back | the inherited `SceneSurface::new(surface, prism, plate)` | a 1.40 momentum became `1.3507252762758684`; plate front / prism back gives `1.3999999999999997` over five launch rays | corrected; every reflective facet-array number regenerated, grade `20 → 50` to `30 → 60 nm` |
| Trust the old launch for the H2 differential reference | 16 × 16 tensor grid of the old launch | 16² `0.146107`, 32² `0.127285`, 64² `0.137028`; eliminated by a 16,384-point Sobol reference at `0.135580` against roulette `0.137300 ± 0.001287` | rejected: tensor grid aliased facet path cuts |
| Let `launch` accept a wedge whose ray cannot cross into the plate | no crossing check on the outward tilt | equal indices, 60° wedge, 53.13° design returned the guided ray unchanged with `g·a ≈ +0.1196` | rejected: tilt and crossing validated on every edge |

Why it won: a coating side and an interface's two media are geometry, not
convention. Stating the side on the surface and making the prism a part that
replaces one wall fixes both the silent reversal and the double-interface risk,
while leaving the cascade bit-identical and every existing frame where it was.

### 4.23 Incidence-aware scalar re-weighting

Every number in this table is §5.27's.

| Alternative | What it does | Best measured result | Verdict |
|---|---|---|---|
| One default weight per `(surface, region, branch)` | the original scalar table (first observed weight) | exact through depth 11; depth 12–14 cell errors `1.70e-6`, `1.70e-6`, `2.42e-6` on paths meeting a face at a second angle | rejected: incidence cosine and side tracked per query, depth 14 errors `1.73e-18` (None), `3.64e-17` (Signature), XYZ `2.60e-18` |
| Refuse every multi-angle key, or cut the test depth to 11 | avoids the ambiguity | discards valid ghost deliveries from depth 12 on | rejected: conflict checked only on delivered queries, only genuine conflicting weights (> 32 eps) refused with key named |
| Coarser cosine bins or delayed incidence storage | cheaper trace-side history | can conflate valid defaults or lose earlier observations after merges | rejected: full cosine bits kept; exact history |
| Compact table with extra defaults only for multi-angle keys, and `Rc` signature history | remove evaluation and byte cost of the new history | evaluation `0.47–0.76×` baseline, retained bytes `−17…26 %`, 8-facet Signature build `0.946×`; net vs `d5b98f6`: build `1.03–1.21×`, eval `0.68–0.96×`, bytes `1.05–1.25×` | **adopted**; exactness and multiplication order unchanged |

Why it won: the scalar table's contract is exactness against a retrace, and a
delivered path can meet the same public event at two incidence angles. Keying
the history on the exact angle and side restores depth 14 and turns an ambiguity
into a named refusal, while the compact representation buys back the evaluation
regression and most of the byte cost.

### 4.24 Detector Stokes: which frame to sum in

Every number in this table is §5.28's.

| Alternative | What it does | Best measured result | Verdict |
|---|---|---|---|
| Sum each hit's incidence-basis Stokes | the original eyebox deposit | two y-polarized beams gave `(1, 0, 0, 0)` instead of `(1, −1, 0, 0)`; Python S1 deficit `0.000237369886` | rejected: bases differ between normal and oblique hits |
| Fixed detector-plane field projection | project the field onto detector x/y with a response model | not implemented as the default; favours one transverse polarization at oblique incidence | opt-in D1 is implemented for polarized point hits (§5.30); the power-preserving rotation model stays the default |
| Shortest rotation of the field to detector `+z`, recomputed per hit | carry the complex field into detector axes | `(1, −1, 0, 0)` to round-off; S0 byte-identical | replaced by the cached rotation below, kept as test oracle |
| Closed-form cached 2×2 rotation of the incidence Stokes, exact `+z` skipped | apply `cos 2α`, `sin 2α` and the handedness sign from a 16-entry exact-direction cache | projection cost `2.323×` `d5b98f6`; cached axes `0.838×`; final rotation `8.1448 → 6.1348 µs` per 366 hits (`0.7532×`), matching the field oracle to `1.14e-15` on `6,144` hits with S0 bit-identical | **adopted** (`736a146`); broad near-normal skip rejected |

Why it won: a detector measures in its own axes, so the sum has to be taken
there — but once the incidence Stokes exists, rotating it by a cached 2×2 matrix
gives the same answer as re-projecting the field and removes the per-hit complex
projection. S0 stays untouched, which is what consumers using the scalar power
depend on.

## 5. Reference material, by subsystem

Three tables per subsystem: reference values the suite pins, benchmarks, and
what was rejected or missed. Tolerances are the ones the tests use, which is
often looser than the accuracy the code actually reaches.

### 5.1 Core: geometry, materials, coatings, polarization

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Air index, 633 nm, 20 °C, 101 325 Pa (Edlén/Birch–Downs) | 1.000271814 | 1e-9 (and 1e-6 against the task's golden 1.000271) | `crates/taffeta-materials/tests/air.rs::golden_air_at_20_c_and_one_atmosphere` | `0496f85` |
| Air index, 589 nm, 15 °C, one atmosphere | 1.000277152 (n − 1 ≈ 2.7727e-4) | 1e-9 | `…/air.rs::edlen_standard_conditions_at_the_d_line` | `0496f85` |
| Air above 2 µm, or outside the fit's wavelength range | NaN by design | exact | `…/air.rs::air_is_undefined_outside_its_fit` | `0496f85` |
| Catalogue glass index against a vacuum index | ≈ 4e-4 lower | 1e-5 | `…/air.rs::catalogue_indices_are_about_4e4_below_vacuum_ones` | `0496f85` |
| MgF₂ quarter-wave AR on n = 1.52 | R = 1.260079 % | golden, exact digits | `crates/taffeta-coatings/src` tests (`LayerStack` goldens) | `03219e8` |
| 10-pair TiO₂/SiO₂ Bragg mirror | R = 0.9998069 | golden | same | `03219e8` |
| navette TMM against the tpt-ported reference TMM, 0/30/60°, both polarizations | agreement | 6e-16 | `crates/taffeta-coatings/src` oracle test | `03219e8` |
| Coating LUT table error at a 1e-4 target, 1000 random points per side | 2.5e-5 … 9.2e-5 | 1e-4 target | `crates/taffeta-coatings/src/lut.rs` tests | `9e8af25` |
| LUT at the critical-angle cell, amplitude | 1.17e-12 and 1.40e-4 (two cells, from 1.40e-2 and 8.02e-3) | — | `crates/taffeta-coatings/docs/step-4b-report.md` | `9e8af25` |
| LUT at the critical-angle cell, phase | 7.3e-5, 3.7e-5 rad | — | same | — |
| Horner sag/gradient against the direct form, 3 146-value probe | within 4.5e-16 (2 ULP) aspheres, 1.7e-16 Zernike | no digest moved | `crates/taffeta-core/src/geometry/**` | `6c41af4` |
| Asphere sag against the analytic value | 1e-12 | 1e-12 | `taffeta-core/src/geometry/asphere.rs` | `68f8cb5` |
| Newton hit point on the analytic sag | 1e-9 mm | 1e-9 | same | `68f8cb5` |
| Miss cull false negatives | 0 in ≈ 510 000 trials across the shape suite | zero by construction | I-geo report, `scripts`-level probe | `6c41af4` |
| Polarization invariant: field transverse to its ray after every branch | |E·k|/|E| ≤ 1e-12 | 1e-12 | `crates/taffeta-core/src/polarization/invariants` over 12 fixtures × 3 invariants | `e63f13f` |
| Polarization invariant: S₀ equals the booked energy | equal | 1e-12 | same | `e63f13f` |
| Polarization invariant: both orthogonal states book the scalar ledger | equal to 2.6e-10 below critical incidence | 1e-12 where no s/p split | same, 12 fixtures | `e63f13f` |
| Folded-path readout against the unfolded twin, 1/2/3 folds | equal | 1e-12 | `crates/taffeta/tests/polarized_folds.rs`, `crates/taffeta-seq/tests/polarized.rs` | `26ce57d` |
| `turning_pair` removed, as a negative control | 7.778e-1 (expansion plate, F3 expander), 2.938e-1 + 8.631e-2 (conical order) | the test must fail | G1 report | `e63f13f` |
| Grating equation (`DGRATING` import) | pinned | 1e-12 | `crates/taffeta-io/tests/tpt_zmx.rs`, `crates/taffeta/tests/grating.rs` | `26ce57d` |
| Irradiance mesh area closure (rectangular and hexapolar topology) | closes | 1e-12 relative | `crates/taffeta-core/tests/irradiance.rs` | `77bed0a` |
| Irradiance identity map and a uniform 2× scaling | energy closes, no folds, nothing outside the grid | 1e-12 relative | same | `77bed0a` |
| Curvature-uncertainty sign convention on an exact quadratic | `values − uncertainty` reproduces the quadratic | max corrected error < 1e-11 (raw error > 0.1) | `crates/taffeta-core/tests/irradiance.rs`, L2 report | `6ab62ca` |

#### Benchmarks

| Case | Measurement | Baseline | Ratio | Conditions | Source |
|---|---|---|---|---|---|
| Coating LUT lookup, one hit | 94.1 ns (91.7–100.3) | exact solve 10.6–12.8 µs | ≈ 111× | release, quiet machine, Phase B review | plan §"Scorecard"; `e68fae` report |
| Same, after W12 | 105.7 ns (101.7–122.7) | 153.4 ns at `9e8af25` | 0.69× | three interleaved runs in one quiet window | [`2026-12-11_task-w12-of-docs-plan-2026-12-md-coating-lut-lookup-speed-an_16dd48.md`](results-data/worker-reports/2026-12-11_task-w12-of-docs-plan-2026-12-md-coating-lut-lookup-speed-an_16dd48.md) |
| LUT build | 138.8–151.2 ms | 141.6 ms | 0.98× | target ≤ 1.2× | same |
| LUT benchmark table's own measured error | 3.79e-2 | 8.26e-2 | 0.46× | after the grazing-cell grading | same |
| Coating solve, cache hit rate | 81.7 ms → 1.8 ms for 8 192 solves | no cache | 46× | release | `0ea7c4` report |
| Polarized cost per surface | 76 ns | 146 ns | 0.52× | after C2 + F1 | plan §"Phase F review" |
| Polarized/scalar on navette (uncached) | 1.05× | ≈ 2× before H1 | — | seq plate, per hit | plan §"Phase H review" |
| Polarized/scalar on the LUT | 1.50× | — | — | seq plate, per hit | same |
| Forbes departure with Horner | 138 ns | ≈ 690 ns | 5.0× | release, one shape | I-geo report |
| Miss cull, Newton calls saved | 7–51 % (freeform shapes, domain), 72–74 % (waveguide, freeform), 95–99 % (stray rays) | — | — | release, ~510 000 trials | I-geo report; plan §"Phase I review" |
| Miss cull cost on a hit | +8.5 ns | — | — | release | I-geo report |

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| A second dispersion library inside Taffeta | would duplicate a published, tested engine | — | navette adopted instead | `0496f85` |
| Coating solved exactly at every hit | 10.6–12.8 µs per solve | ~100× slower tracing with real coatings | LUT adopted, exact solve kept as the oracle | `e68fae` report |
| Bilinear phase blend reaching a 1e-3 rad gate that includes cos θ = 0 | unreachable: phase turns over inside the cell; measured 2.51e-3 rad | tracer energy unaffected (R = 1, T = 0 in TIR) | bounded analytically, `target_met = false`, first cell graded | W12 report; `lut.rs` docs |
| Global case-insensitive material keys | a SCHOTT `BAF2` and a crystal `BaF2` cannot coexist; the last insert wins silently | wrong glass, no warning | catalogue-scoped lookup with ordered resolution and reported ties | `abfe03c` |
| Fresnel coating answering the same interface twice per hit | 15.1 of 22 ns in `branch_amplitudes` | blocked seq polarized ≤ 1.35× | fused `Coating::answer` door (H1) | G1 report; `d1f754b` |
| A 2×2 accumulation without a matrix (G1) | 0.4 % — noise | none | rejected | G1 report |
| `interaction::Answer` as a thread-local scope (H1) | hidden control flow | — | replaced by a `Context` field in H1b, digests unchanged | plan §"Phase H review" |

### 5.2 Sequential tracing and analyses

Fixture: the Optiland Tutorial 3d Cooke triplet — radii 19.2459, −991.597,
−35.6705, 23.7161, 995.722, −22.5734 mm; thicknesses 4 / 2.48561 / 4 / 1 / 4 mm
of SK16, air, F2, air, SK16; image distance 39.0944 mm; EPD 10 mm; stop on
Optiland's surface 4; 0.5876 µm primary; fields 0°, 14°, 20°.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Cooke EFL | 50.002 mm (traced 50.001378) | ±0.01 | `crates/taffeta-seq/tests/paraxial_reference.rs::the_cooke_triplet_has_the_published_focal_length` | `18ae835` |
| Double Gauss EFL / back focal length | 100.2 / 61.418 mm (traced 100.207237 / 61.420024) | ±0.02 / ±0.01 | `…/paraxial_reference.rs::the_double_gauss_has_the_published_focal_length_and_back_focus` | `18ae835` |
| Glass indices against their datasheets (n_d) | as tabulated | 2e-5 | `…/paraxial_reference.rs::the_glass_indices_match_their_datasheets` | `18ae835` |
| Glass Abbe numbers | as tabulated | 0.5 | same | `18ae835` |
| ABCD matrix against the y-nu trace | agree | 1e-10 (y), 1e-14 (u) | `…/paraxial_reference.rs::the_abcd_matrix_agrees_with_the_y_nu_trace` | `18ae835` |
| ABCD determinant = n_object / n_last | equality | 1e-12 | same | `18ae835` |
| Paraxial against the real ray trace (EFL) | 5.6e-12 relative | — | `crates/taffeta-seq/tests/paraxial_vs_real.rs` | `18ae835` |
| Cooke on-axis spot RMS | 0.010743470 mm, digit-for-digit in an independent from-scratch tracer | exact | `crates/taffeta-seq/tests/spot.rs::the_cooke_triplet_on_axis_spot_radius_is_cross_checked` | `18ae835` |
| Optiland tutorial RMS spot table, on axis (0.4861 / 0.5876 / 0.6563 µm) | 0.03072 / 0.03120 / 0.03341 mm | 1 % | `crates/taffeta-seq/tests/optiland_cooke.rs::the_tutorial_rms_spot_table_is_reproduced_on_axis` | `d0fc83c` |
| Optiland tutorial off-axis spots (14°, 20°) | 0.022245 / 0.047679 mm against published 0.02225 / 0.04768 | 1 % | `…/optiland_cooke.rs::the_tutorial_off_axis_spots_are_reproduced` | `d0fc83c` |
| Chief-ray heights, seven surfaces | match Optiland | 7e-6 mm | same | `d0fc83c` |
| Cooke OPD RMS, on axis / full field | 1.483047 / 1.836861 waves against Optiland 1.483616 / 1.834063 | — | `crates/taffeta-seq/tests/opd.rs` (Cooke pins), C4 follow-up | `4b848a5` |
| Fringe Z3 at full field | 0.130817 against Optiland 0.131278 | — | `crates/taffeta-seq/tests/seidel_zernike.rs::the_zernike_fit_matches_optiland` | `4b848a5` |
| Noll Z3 at full field | 0.065411 against 0.065641 | — | same | `4b848a5` |
| Seidel sums per surface against Optiland | match, with Optiland = the negative of Welford | 2e-5 (the SK16/F2 Sellmeier fits) | `…/seidel_zernike.rs::the_seidel_sums_are_the_negative_of_optiland` | `4b848a5` |
| Chromatic Seidel sums | agree in Welford's convention | 2e-2 | `…/seidel_zernike.rs::the_chromatic_sums_are_reported_in_welfords_convention` | `4b848a5` |
| Marginal heights and slopes, per surface | match Optiland | 1e-6 relative (1e-4 mm at the image) | `…/seidel_zernike.rs::the_paraxial_rays_match_optiland` | `4b848a5` |
| Lagrange invariant | −1.8198511713310117 | 1e-9 | same | `4b848a5` |
| Entrance pupil position | −9.60880437 mm | 1e-5 | same | `4b848a5` |
| Traced ρ⁴ wavefront coefficient | +W040 = 8.156e-2 against 8.144e-2 | — | C4 follow-up | `4b848a5` |
| Zernike energy identity rms(fit)² + rms(residual)² = rms(OPD)² | equality | 1e-9 | `seidel_zernike.rs` | `4b848a5` |
| Paraboloid on-axis wavefront | flat | 1e-6 waves (measured 5.75e-12) | `crates/taffeta-seq/tests/opd.rs::a_perfect_paraboloid_has_a_flat_on_axis_wavefront` | `18ae835` |
| Aberration-free off-axis system, Z2/Z3 | 1e-12 waves (the old expression gave −7.7e3 waves) | 1e-12 | C4 follow-up test | `4b848a5` |
| Chief ray OPD | 0 | 1e-9 | `…/opd.rs::the_opd_of_an_off_axis_field_is_referred_to_the_chief_ray` | `4b848a5` |
| Per-surface optical paths summing to the total | equality | 1e-12 | `…/opd.rs::the_per_surface_optical_paths_add_up_to_the_total` | `18ae835` (Neumaier summation added in `6c41af4`) |
| FFT MTF against Optiland, 128 pinned values | worst absolute difference 1.9e-3 | 2e-3 | `crates/taffeta-seq/tests/psf_mtf_optiland.rs::the_cooke_fft_mtf_matches_optiland` | `86e7533` |
| Geometric MTF against Optiland, 64 pinned values | worst absolute difference 1.6e-3 | — | `…/psf_mtf_optiland.rs::the_cooke_geometric_mtf_matches_optiland` | `86e7533` |
| Strehl ratio, on axis | agree | 3.7e-3 relative | `…/psf_mtf_optiland.rs::the_cooke_strehl_ratio_matches_optiland` | `86e7533` |
| Strehl at 20° | agree | 3.9e-5 | same | `86e7533` |
| Aberration-free MTF, ideal and traced paraboloid | 2/π(φ − cos φ sin φ) | 3.5e-4 and 8.9e-4 | E3 report | `86e7533` |
| Defocus 2/4/8 µm against Maréchal | matches | 0.02–0.6 % | E3 report | `86e7533` |
| PSF transform against its autocorrelation | equality | 4.7e-15 | E3 report | `86e7533` |
| Packet against scalar, per ray (position, direction, OPL, block reason, stopping surface) | equal | 1e-12 | `crates/taffeta-seq/tests/packet.rs` | `77a6c82` |
| Irradiance, defocused f/40 disc, 397 rays, analytic 4.693670 | 4.672056 (0.53 % RMS, 0.90 % max) | — | `crates/taffeta-seq/tests/irradiance.rs::defocused_disc_matches_analytic_irradiance_and_beats_binning_noise` | `77bed0a` |
| … the same map, binning at 397 rays | 22.05 % RMS | — | same | `77bed0a` |
| Tube map against a 99 919-ray CloudInCell binning, 121 interior cells | 0.0185 % RMS | — | `…/irradiance.rs::tubes_at_400_rays_agree_with_dense_cloud_in_cell_binning` | `77bed0a` |
| Annular baffle r ∈ [2, 5] mm | shadow strictly 0.0 | exact | `…/irradiance.rs::vignetting_aperture_keeps_clipped_region_dark` | `77bed0a` |
| Lens energy closure, f/40 disc | 0.175 % | — | L1 report | `77bed0a` |

#### Benchmarks

| Case | Measurement | Baseline | Ratio | Conditions | Source |
|---|---|---|---|---|---|
| Seq trace, Cooke, per ray | 1.10–1.15 µs | 1.739 µs | 0.63× | release, quiet, after E1 | plan §"Phase E/D review" |
| 721-ray Seidel + OPD + Zernike-37 | 0.456 ms (0.454–0.481), OPD 0.40–0.43, fit 0.046–0.050 | 2.09 ms | 0.22× | release, after F2 | F2 report; plan §"Phase F review" |
| Same, 127 rays | 0.11–0.14 ms | 0.332 ms | ≈ 0.36× | release | plan §"Phase F review" |
| Diffraction MTF, one field, 64² pupil, 256 padded | 3.80–3.99 ms (pupil trace 1.50–1.61, PSF 1.5–1.6, MTF 0.57) | 7.19–7.25 ms | 0.55× | release | F2 report; plan §"Phase F review" |
| Packet bundle, Cooke, 721 rays | 3.63–3.67 M rays/s (3.22–3.26×) | 1.11–1.14 M rays/s | 3.22–3.26× | default build, one run A/B in-run | plan §"J1a review" |
| Same under PGO + v3 | 5.49 M rays/s | — | 5.47× | `scripts/pgo-v3.sh bench` | same |
| MTF pupil stage, 1 / 8 threads | 2.52–2.59× / 2.32–2.40× | — | — | default build | same |
| Seidel + OPD(721) + Zernike, 1 / 8 threads | 2.36–2.53× / 2.05–2.17× | — | — | default build | same |
| Forbes system, compile refusal against forced scalar | 0.99–1.00× | — | ≈ 1.00× | the refusal is one pass per bundle | same |
| Packet polarized vs packet scalar, Cooke | 1.73× (default), 1.46× (PGO + v3) | — | — | same lane Fresnel path for both modes | J1b review report |
| Packet polarized vs full scalar polarized | 0.29× (default), 0.18× (PGO + v3) | — | — | shared machine | J1b report |
| Ray-grid ledger error, M1 beams against the deterministic tree | 1.16e-1 … 8.64e-3 on the 1-D plate, 4×4 → 64×64 | closed-form edge-quantisation term | — | release | `measured 2026-12-13`, [`results-data/raw/beam-m1-tables-2026-12-13.txt`](results-data/raw/beam-m1-tables-2026-12-13.txt) |
| Tube-map estimate cost | 2.559 ms median (single-threaded) against a 9.241 ms trace | — | 27.7 % of trace (L1) | 10 267 rays, 64² grid, 5 runs, shared machine | L1 report |
| Tube raster cost after L2 | 0.852 ms at 32 threads, 1.331 ms at 1 | 27.1 % (L1) | 10.0 % / 15.6 % of an 8.388 ms trace | 3 quiet runs, 3-surface singlet | L2 report; plan §"Review notes (2026-12-13)" |
| Tube uncertainty cost | 2.130 ms at 32 threads, 3.964 ms at 1 | — | 25.4 % / 47.0 % of trace | same | L2 report |

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| Launcher placing the entrance pupil at the first vertex when the stop has no clear aperture | shifted off-axis beams by tan θ × 9.61 mm (2.40 mm at 14°, 3.50 mm at 20°) | the tutorial's off-axis spots were 2.8–3.4× too large (0.075153 / 0.135608 mm) | pupil position taken from the stop index alone | C4-follow-up and Cooke reports; `d0fc83c` |
| OPD sign as implemented before C4 | the negative of the standard wavefront | pinned tests stated the negated convention | sign flipped to reference-minus-ray, pins inverted | C4 report; `4b848a5` |
| Off-axis reference sphere weighed by the exit direction | 396-wave spurious tilt | full-field OPD meaningless | measured along the launch direction | C4 follow-up; `4b848a5` |
| Silent 1e6 mm reference sphere when the stop has no clear semi-diameter | 1.485089 / 1.857864 waves against Optiland's 1.483616 / 1.834063 | wrong by 5× the real aberration | `ParaxialSystem::exit_pupil_position`; `SeqError::NoStop` if no stop | C4 follow-up |
| ≤ 1 ms for the 721-ray analysis inside `taffeta-seq` (Phase C target) | 1.69 ms, 81 % of it core intersect + interaction | target deferred to Phase E | met later by F2's cache + parallel bundle (0.456 ms) | plan §"Phase C review", §"Phase F review" |
| ≤ 5 ms diffraction MTF from inside the analysis files | 7.14–7.34 ms, of which the 4 096-ray pupil trace alone is 5 ms | target deferred | met by F2's pupil-grid reuse and parallel trace (3.80–3.99 ms) | plan §"Phase E/D review" |
| 80° wide-field aiming without a fallback | 25 iterations, no stop hit | the fisheye case failed | multi-start fallback (`AimPath::MultiStart`) converges to 8.08e-10 mm | C3 report |
| `lto = "fat"` + `codegen-units = 1` | nothing beyond 2–3 % | no bench moved | not adopted | F1 report |
| A warm thread pool for the analyses | a cold `std::thread::scope` costs 210–250 µs at eight threads | would land 721 rays near 0.9 ms but double the 127-ray case | not taken; F2's batching won instead | E1 report |

### 5.3 Waveguide: deterministic, roulette, guided roulette, sampled sources

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Out-coupler series, one in-coupled beam | 0.3 / 0.21 / 0.147 / 0.1029; delivered 0.7599 = 1 − 0.7⁴ | analytic | `crates/taffeta-waveguide/tests/eyebox.rs::efficiency_reproduces_the_analytic_out_coupler_series` | `18ae835` |
| Scalar ledger, five fixtures, every bucket and field as bit patterns | expansion 776 interactions, rimmed expansion 808, Fresnel slab 18 840, cascade 80 050, light pipe 4 988 | bit-identical to digests recorded at `0963484` | `…/ledger.rs::the_scalar_ledgers_are_bit_identical_to_the_recorded_ones` | `26ce57d` |
| Polarized ledger (fields, 3×3 operators, Stokes words, each detector hit) | bit-identical | digests recorded before the loop was touched | `…/ledger.rs::the_polarized_trace_is_bit_identical_to_the_recorded_one` | `26ce57d` |
| Both orthogonal states deliver the scalar ledger (expansion plate) | equal | 1e-12 | `…/ledger.rs::both_states_deliver_the_scalar_ledger_on_the_expansion_plate` | `26ce57d` |
| TIR pipe, 15 bounces | exits at (20.5, 0, 0.125) mm, no loss | 1e-9 | `…/light_pipe.rs`, milestone-1 report §5 | `18ae835` |
| In-coupler momentum | n sin θ = 1.4 = λ/Λ | analytic | `…/in_coupler.rs::the_in_coupled_beam_carries_the_grating_momentum` | `18ae835` |
| Symmetric plate → symmetric map | mirror-symmetric | below 1e-12 | `…/eyebox.rs::a_symmetric_system_gives_a_symmetric_map` | `18ae835` |
| Ideal partial mirrors designed for equal output | 1/n each | analytic | `…/partial_mirror.rs::ideal_mirrors_designed_for_equal_output_deliver_one_over_n_each` | `18ae835` |
| Flat cascade decay | geometric | analytic | `…/partial_mirror.rs::a_flat_cascade_decays_geometrically` | `18ae835` |
| navette partial mirrors with absorption | ledger closes, deficit in `absorbed` | 1e-12 | `…/partial_mirror.rs::navette_partial_mirrors_close_the_ledger_with_absorption` | `03219e8` |
| Graded coupler, per beam | flat at 0.25 | min/max 1e-16…2e-16 | milestone-1 report §6 | `18ae835` |
| Roulette mean out-coupling | 0.7597 against the analytic 0.7599, 3 SE = 0.0091 | inside 3 SE | milestone-1 report §7 | `18ae835` |
| 256-seed unbiasedness (J3 guided, scalar and Stokes) | 2.07 / 0.59 SE (scalar / Stokes); 1.86 SE reflection-only; 1.44 SE randomized table | ≤ 3 SE | J3 report; `cb03ec9` | `cb03ec9` |
| Ledger closure under the roulette cutoff | ≤ 1e-10 per ray | 1e-10 | K1 report | `e525c41` |
| Bias fixture (cutoff 0.04 against a 1e-12 reference), scalar RMS | truncation 45.73 %, roulette 1.83 % | — | K1 report | `e525c41` |
| Facet array ledger, scalar and polarized (`af2044c` default) | closes, including `roulette_adjustment` | 1e-10 | `…/facet_array.rs::the_ledger_closes_scalar_and_polarized` | `e525c41` |
| Sampled source, unbiasedness (fast tests) | 0.36 SE Sobol / 0.88 SE Pseudo; ledger ≤ 1e-10; 1-vs-4-thread bit-identical | — | `…/sampled_source.rs` | `4343b3c` |
| Multi-position evaluation against separate runs | bit-identical | exact | `…/sampled_source.rs` | `4343b3c` |
| Uniformity error bars, calibration (32 seeds, 262 144-ray reference) | min/max 0.857–1.159, CV 0.827–1.183 at B ≥ 8 (2026-12-25; K3 review: 0.830–1.224 and 0.746–1.043) | declared/measured within 0.8–1.25 | K3 review report, [F7 report](f7-measurements-report.md) | `4343b3c` |
| Equilateral prism at minimum deviation, n = 1.5, A = 60°, side 40 mm | 37.180756°; the internal ray at A/2 = 30° from the base normal; the exit at the face midpoint (10, 17.320508) mm; deviation from the incoming direction | 1e-9 rad | `…/prism.rs::an_equilateral_prism_deviates_at_the_minimum_deviation_angle`; `taffeta-py/tests/test_prism.py` of the same name | `e152c32` |
| Right-angle prism, 30 mm legs, n = 1.5 | the 45° hypotenuse reflects by total internal reflection (critical angle 41.810315°), the turn is π/2, the exit is at (0, 15) mm along −x | 1e-9 | `…/prism.rs::a_right_angle_prism_turns_the_beam_ninety_degrees_by_tir`; pytest of the same name | `e152c32` |
| Dove prism, 60 × 10 mm, n = 1.5 | parallel exit (1, 0, 0) at y = 8.964325 mm for y₀ = 5 mm and 5.964325 mm for y₀ = 8 mm — inverted; the dip inside is 16.874494° | 1e-9 | `…/prism.rs::a_dove_prism_returns_a_beam_parallel_and_inverted`; pytest of the same name | `e152c32` |
| Prism ends | absorbing books the light at the edge (1.0); polished refracts it out (edge 0, escaped > 0.96) | 1e-12 | `…/prism.rs::the_ends_absorb_by_default_and_refract_when_polished`; pytest of the same name | `e152c32` |
| Prism face apertures | every corner of the solid on exactly two faces; each end is the section polygon | 1e-9 | `…/prism.rs::the_face_apertures_tile_the_solid` | `e152c32` |
| Prism sections' rejection rules | clockwise, repeated vertex, repeated close, self-crossing, fewer than three, non-finite, and a Dove whose ends meet | a `ValueError` carrying the message | `…/prism.rs::a_section_that_is_not_a_counter_clockwise_outline_is_rejected`; `test_prism.py` | `e152c32` |

#### Benchmarks

| Case | Measurement | Baseline | Ratio | Conditions | Source |
|---|---|---|---|---|---|
| 1-D expansion fixture, scalar | 2.36 M rays/s (2.35–2.42) | 1.72 M | +37 % | Phase B review, 3 runs | plan §"Scorecard" |
| Same, later phases | 2.49 M (C), 2.40–2.54 M (C), 2.34 M (C2) | — | — | quiet machine | plan §"Phase C review"; C2 report |
| Fresnel slab, scalar | 3.32 M (B) → 3.40 M (C) → 3.78 M (E) → 3.80–4.06 M (F) → 3.81–3.87 M (G) → 3.73–3.84 M (H) | 2.67 M at Phase A | +24 % … +52 % | release, 3 runs each | plan review tables |
| 40-mirror cascade, default search | 637 k (B) → 693 k (C) → 741 k (E) → 680–732 k (F) → 694–749 k (G) → 706–750 k (H) | 556 k | +15 % … +34 % | release | plan review tables |
| BVH broad phase against the linear scan | 5.8× on a 40-mirror cascade | linear scan | 5.8× | 40 000 rays, bit-identical | `d0fc83c` |
| Waveguide polarized/scalar | 2.72–2.99× → 1.71× (B) → 1.48× (C) → 1.37× (C2) → 1.60× (E) → 1.47× (F) → 1.38× (G) → 1.46× region (H) | — | — | 8 runs per phase, medians | plan review tables |
| Allocation per interaction (scalar / polarized) | 0.13 / 0.16 | 1.29 / 0.35 | 0.10× / 0.46× | release, counting allocator | W11 report |
| Bytes per polarized interaction | 105 | 1 371 | 0.077× | same | W11 report |
| Tree size, 40-facet array | 794 / 6 660 / 102 681 / 924 471 branches per ray at 1e-4 / 1e-6 / 1e-8 / 1e-10; 2-D 5.6e6 at 1e-10 | — | — | release | plan §"Phase H review" |
| Tree size, returning-fold plate | 1 795 / 7 295 / 117 455 / 1 992 417 / 3 219 974 at 1e-4 … 1e-10, deepest branch 314 | — | — | release | G2 report |
| Roulette vs deterministic, returning fold at 1 % RMS | eyebox-aware 52.3 ms against deterministic 73.7 ms | — | 1.4× | cutoff 1e-7, 1 % | G2 report; plan §"Phase G review" |
| Eyebox-aware vs plain draw, deep plate (34 hits/ray) | 0.028× the plain draw's time at equal error (3.4 ms at 2.5 % rms against 18 ms at 6.5 %) | — | 36× | 3 release runs | E2 report; plan §"Phase E/D review" |
| Eyebox-aware vs plain draw, 2-D expander at equal error | 5.4 ms against 423 ms | — | 1/78 | release | F3 report; plan §"Phase F review" |
| Eyebox-aware vs plain draw, five reruns | 0.73–0.87× the plain draw's rate | — | — | best of 200 passes (was best of 5) | plan §"Phase F review" |
| 1 % target on 40 facets, Phase H configuration | 1 425 rays, 22.43 ms, measured 0.728 % (K1 default) | 1 575 rays, 1.127 % before K1 | 0.90× rays, 0.65× error | 5 seeds, default batches | K1 review report |
| 1 % target on 2-D facets | 9 360 rays, 169.33 ms, measured 0.694 % | 9 252 rays, 0.630 % before K1 | — | same | same |
| Conservative stop rule at 1 % | ≥ 87.5 % of seeds ≤ 1.1 %, medians 0.43–0.79 %, at ≈ 2.4× rays | — | — | 24 seeds | J3 round 2 report |
| Sampled source B1, 40 facets, deterministic | Pseudo 18 944 rays against Sobol 1 024 (2026-12-25; first run 20 992) | — | 18.5× | 3×3 eyebox, 5-D source, 16 seeds | [F7 report](f7-measurements-report.md) |
| Sampled source B1, 2-D facets, batch 64 | 704 against 384 rays (first run 768 against 320) | — | 1.83× | — | [small items](followup-small-items-report.md) |
| Guided roulette, 40 facets at 1 % | 26.1 ms / 1 564 rays | deterministic 13.4 ms; eyebox-aware 22.4–24.9 ms | — | Phase H configuration, 5 seeds | J3 report; K1 review |
| Guided roulette, 2-D at 1 % | 21 961 rays, 355.5 ms | eyebox-aware 21 789 rays, 405.3 ms | 11 % faster in wall time | round 2 | J3 round 2 report |
| RQMC on the draws (J2), 40 facets / 2-D / fold | 1 350 vs 1 475; 7 803 vs 9 351; 3 275 vs 3 150 rays | — | 1.09× / 1.20× / 0.96× | 24 seeds, Phase H configuration | J2 report; plan §"J2 review" |

Note (2026-12-20): the 40-facet tree-size row above was measured on the
pre-fix coupler launch; the regenerated counts, with 30/20/10 facets and the
2-D array, are in §5.25.

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| Cascade walls cost ≤ 5 % (Phase A) | +7 to +17 % with the corrected test; the shipped test kept the worst of five runs and printed the cost with the wrong sign | the only missed target of Phase B | fixed, then met in C1 (−2.2 % median; full rim +54…60 % → +12.5 %) | plan §"Scorecard"; W11 report |
| Roulette ≥ 10× faster than deterministic at 1 % (F3, G2, H2) | F3: deterministic 4.6× *faster*; G2: 1.4×; H2: 2.8× extrapolated, then withdrawn to 26.1 ms against 14.8 ms; repeated 2026-12-24 at 35.6 ms against 17.1 ms | the target is only reachable on a plate with ≈ 7× more hits per ray than any measured (N ≥ 7.9e5 at 80 mm against 1.15e5) | not chased further without a real design that needs it | plan §"Phase F review", §"Phase G review", §"Phase H review" |
| Eyebox look-ahead as a general win (C1) | exact on the expansion fixture, which *is* the deterministic trace (335 vs 335 hits) | unproven where it mattered | carried to E2/F3/G2, where it wins only when the tree explodes | plan §"Phase C review" |
| Guided roulette (J3) | misses all three targets (40 facets 26.1 vs 13.4 ms; 2-D 9 433 vs 9 351 rays; fold 3 539 vs 3 150) | no default change | opt-in; `EyeboxAware` stays the default | plan §"J3 review" |
| Guided cutoff applied to unweighted power | bias 2.2 / 28.0 / 2.0 % at 1e-4 | would have made every guided row optimistic | `1/p` folded into the transported weight | J3 round 2 report |
| First-crossing stop rule | single runs reach 1.4–1.8 % at a 1 % request | over-optimistic error bars | `StopRule::Conservative` (opt-in) or honest inflation | J3 round 2 report |
| RQMC on roulette draws (J2) | 1.09× / 1.20× / 0.96× against a ≥ 1.5× bar; variance slope still ≈ −1 | the line was closed | no-go; code kept on `experiment/j2-rqmc` | plan §"J2 review" |
| Optional stochastic source in J2 | the sources are discrete grids, so there was nothing to scramble | part of J2 was not buildable as written | dropped, then built properly in K3 | J2 report |
| A 0.5 % bias floor at the default cutoff 1e-4 | below-cutoff `Worth::Split` branches were dropped without re-weighting | no roulette target below 0.5 % was reachable | K1 unbiased cutoff, default in roulette mode | plan §"Phase K" |
| `batch_of` cycling `rays[i % len]` with a Sobol stream | stride-9 aliasing: the 2-D fixed-N row regresses to 0.26×, flipping to 4.03× when grouped at 1e-6 | — | avoided by construction in K3 | J2b report |
| Polarized ledger inventing energy on `Regional` faces | summed to 94.81 or 60.04 where scalar sums to 151.98 (35 % invented) | a wrong number in every polarized waveguide report | `Interaction::kind_at`, digest re-pinned | E2 report; plan §"Phase E/D review" |
| Roulette look-ahead timing test keeping the best of 5 | swung ≈ 3× between runs, failed its assertion once | a flaky bench claim | best of 200; 0.73–0.87× in five reruns | plan §"Phase F review" |
| Culling a non-transverse `ŝ` on conical diffraction orders | up to 60 % of one input state booked as absorbed | wrong polarized results on gratings and at normal incidence | `turning_pair`, four tests, digests re-pinned | plan §"Phase F review"; G1 report |

### 5.4 Exact beams: M1 and M1b

Fixture set: partial-mirror cascade, 40-mirror cascade, 8-facet array, 40-facet
array, 1-D expansion plate, 2-D expansion grating plate (1.5 mm, n = 1.75,
532 nm, 40 facets at 26.57°).

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Beam energy ledger closure | ≤ 5.6e-16 (worst row); 2.22e-16–5e-15 in the fresh run | 1e-12 target | `crates/taffeta-waveguide/tests/beam.rs::m1_validation_and_speed_tables` | `404b4d6` |
| Polarized beam Stokes against `Tracer::trace_polarized` (30° Fresnel split, 1-D plate) | matches | < 1e-9 relative | `…/beam.rs` | `404b4d6` |
| Beam efficiency against 1 048 576 roulette rays, 8-facet array | beam 0.4304405, roulette 0.4305863 ± 0.0001504 (95 % CI), \|diff\| 1.458e-4 | 1.90σ, inside the CI | `…/beam.rs` | `404b4d6` |
| Slab fast path against the general 3-D path | agrees (open and absorbing rims) | < 1e-12 | `…/beam.rs` | `404b4d6` |
| `PathSignature` re-weighting reproduces `DetectorBeam::power` | exact | < 1e-12 (M1), ≤ 1e-12 (M1b `Signature`) | `…/beam.rs` | `404b4d6`, `28d4585` |
| M1b merging against unmerged M1 | agrees | 1e-10 | `…/beam.rs::m1b_merge_bench_and_profile` | `28d4585` |
| M1b ledger closure, all policies | closes | 1e-12 (measured 0–5e-15) | same | `28d4585` |
| Default merge policy is `Auto` with a per-piece cutoff | pinned on the 8-facet array against M1 | — | `…/beam.rs` (default-policy test) | `af2044c` |
| Ray-grid error against the closed-form edge-quantisation term, 4×4 … 64×64 | 1.16e-1 / 1.16e-1 / 8.88e-3 / 8.88e-3 / 8.88e-3 (partial-mirror cascade) | the closed form, to 1e-9, at every grid size | `…/beam.rs` | `404b4d6` |
| … 1-D expansion plate | 1.39e-1 / 6.04e-2 / 3.01e-2 / 1.74e-2 / 8.64e-3 | same | same | `404b4d6` |
| … 8-facet array | 4.29e-2 / 8.35e-3 / 2.70e-3 / 2.79e-4 | same | same | `404b4d6` |
| … 40-mirror cascade | 2.14e-1 / 3.56e-2 / 2.68e-2 (32×32) / 4.42e-3 | same | same | `404b4d6` |

#### Benchmarks

Fresh run, `measured 2026-12-13` at `af2044c` on the machine in §1, single
release run, `--test-threads=1`; raw output in
[`results-data/raw/beam-m1-tables-2026-12-13.txt`](results-data/raw/beam-m1-tables-2026-12-13.txt) and
[`results-data/raw/beam-m1b-merge-2026-12-13.txt`](results-data/raw/beam-m1b-merge-2026-12-13.txt).

| Case | Measurement | Baseline (roulette < 0.1 % rel SE) | Ratio | Conditions | Source |
|---|---|---|---|---|---|
| 2-D expansion plate, slab fast path | 0.51 ms | 539.92 ms (359 424 rays) | 1048.8× | release, one run | measured 2026-12-13 |
| 2-D expansion plate, M1 report | 1.17 ms | 628.35 ms | 535.5× | worker's shared machine | [`2026-12-13_m1-exact-polygon-beam-tracing-for-planar-waveguides_4ee578.md`](results-data/worker-reports/2026-12-13_m1-exact-polygon-beam-tracing-for-planar-waveguides_4ee578.md) |
| 8-facet array (cut 1e-6) | 11.19 ms | 347.62 ms (52 224 rays) | 31.1× | release | measured 2026-12-13 |
| 8-facet array, M1 report | 17.23 ms | 376.15 ms | 21.8× | shared machine | M1 report |
| 40-facet array (cut 1e-4) | 76.18 ms (13 911 beams) | 1 328.53 ms (101 376 rays) | 17.4× | release | measured 2026-12-13 |
| 40-facet array, M1 report | 119.03 ms | 1 487.09 ms | 12.5× | shared machine | M1 report |
| 40-mirror cascade | 1.12 ms | 23.33 ms (10 240 rays) | 20.8× | release | measured 2026-12-13 |
| 40-mirror cascade, M1 report | 2.78 ms | 27.15 ms | 9.8× | shared machine | M1 report |
| Slab fast path against the general 3-D path | 0.059 vs 0.103 ms (1-D), 0.51 vs 0.88 ms (2-D) | — | 1.75× / 1.71× | release | measured 2026-12-13 |
| Same, M1 report | 2.39× (2-D), 1.73× (1-D) | — | — | shared machine | M1 report |
| M1b `Auto` on the 2-D plate | 0.331 ms (257 pieces) | `None` 0.383 ms; roulette 575.64 ms | 1741.2× | median of 3 | measured 2026-12-13 |
| M1b `Auto` on the 8-facet array | 8.544 ms (3 172 pieces) | `None` 9.693 ms; `Geometry` 87.18 ms | 0.88× `None`, 31.1–39.2× roulette | median of 3 | same |
| M1b `Auto` on the 40-facet array | 41.242 ms (12 790 pieces) | `None` 72.570 ms; `Geometry` 2 061.867 ms | 0.57× `None`, 31.1× roulette | median of 3 | same |
| M1b `Auto` on the 40-mirror cascade | 0.828 ms (84 pieces) | `None` 0.824 ms | 1.01× | median of 3 | same |
| M1b `Auto` on the partial-mirror cascade | 0.029 ms (10 pieces) | `None` 0.024 ms | 1.20× (fixed worklist cost) | median of 3 | same |
| M1b `Geometry` on the 40-facet array | 2 061.867 ms (512 657 pieces, peak 7 944) | — | 28× *slower* than `None` | median of 3 | same |
| M1b stage profile, `Auto` at 40 facets | overlay 6.04 ms (14.6 %), visibility 25.22 ms (61.1 %), hits 7.25 ms (17.6 %) of 41.24 ms | — | median of 3 | same | same |

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| ≥ 100× over roulette on the facet arrays (M1 target) | 535× on the plate, but 21.8× (8-facet) and 12.5× (40-facet) unmerged | M1b was supposed to close the gap | M1b closed it only on plates | plan §"Review notes (2026-12-13)" |
| Full `Geometry` merging on reflective arrays | 512 657 pieces against 13 911 unmerged beams; 2.06 s against 72 ms | fragmentation, not merging | `Auto` policy with exact-coincidence hashing and a non-fragmenting trial overlay | M1b report; `28d4585`, `af2044c` |
| `Signature` merging as the cheap compromise | more pieces than `None` on both reflective arrays (6 469 vs 3 668; 20 705 vs 13 911) | slower and no bound | kept only because it makes M1c re-weighting exact | M1b report |
| M1's original ray-grid agreement target ("within 1e-9 of the deterministic tree") | cannot hold: a cell-centre grid places each beam edge to one column, and 16/32/64 alias to the same value on the partial-mirror cascade | the target was wrong, not the code | target restated as the closed-form edge-quantisation term, checked at every grid size | `eeba19d`; plan §"Review notes" |
| M1c trace-once re-weighting, and finite-pixel Gauss–Legendre quadrature | the re-weighting is built (`a754dce`, §5.20); the quadrature was not, because the monomial table carries exact precomputed polygon–cell overlap weights instead | no remeasurement of the M1 addendum's quadrature case, and no source says whether it is still wanted | re-weighting adopted; the quadrature is an open gap, not a rejected path | `a754dce`; plan §"M1c"; M1 addendum report |
| M1b worker's 2-D plate figure as the headline | 1510× at that commit, 1741× after `Auto` | headline moved | quote the current policy and the date | M1b report; `af2044c` |

### 5.5 Colour (C1)

`crates/taffeta-color` has no dependency on `taffeta-core`: CIE observers,
V(λ) and the photometric constants come from navette 0.12, and everything is
computed from them.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Colour-matching functions outside 360–830 nm | exactly [0, 0, 0] | exact | `crates/taffeta-color/tests/color_tests.rs::cmf_observers_and_bounds` | `91448fd` |
| ȳ(555 nm), both observers | > 0.9 | — | same | `91448fd` |
| Display white (equal-energy through the CIE observer) | r = g = b = 1 | 1e-3 | `…/color_tests.rs::wavelength_display_rgb_spectrum_progression_and_bounds` | `91448fd` |
| D65 chromaticity (x, y) | (0.3127, 0.3290) | 1e-4 each | `…/color_tests.rs::equal_energy_and_d65_chromaticity` | `91448fd` |
| D65 correlated colour temperature (McCamy) | 6504 K | ±50 K | same | `91448fd` |
| D65 u′v′ | (0.1978, 0.4683) | 1e-4 each | same | `91448fd` |
| A line set of weight 2.5 through the CMF table | 2.5 × the tabulated CMF | 1e-12 | same | `91448fd` |
| 1 W at 555 nm | 683 lm (683.002 lm/W) | 0.1 % | `…/color_tests.rs::photometry_peak_and_flat_efficacy` | `91448fd` |
| `luminous_efficacy(555 nm)` against the flux of a 1 W monochromatic source | equal | 1e-12 | same | `91448fd` |
| Equal-energy white flat-efficacy | 182.45783605751407 lm/W | 1e-9 | same | `91448fd` |
| Scotopic > photopic, mesopic strictly between | ordering | — | same | `91448fd` |
| Lux from a 555 nm 1 W source; luminance from 1 000 cd over 0.1 m² | equal to the flux; 10 000 cd/m² | 1e-9 each | same | `91448fd` |
| `XyzMap` on a uniform map | no excluded cells; Δu′v′ = 0; luminance min/max = 1 | 1e-12 | `…/color_tests.rs::xyz_map_uniformity_and_dark_exclusion` | `91448fd` |
| Δu′v′ on a hand-computed two-cell map | the hand value | 1e-12 | same | `91448fd` |
| CIEDE2000 on a uniform map | 0 | 1e-12 | same | `91448fd` |

#### Benchmarks

None. The crate is closed-form arithmetic on small tables; no cost test was
written and none is claimed.

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| The viewer's hand-made wavelength-to-RGB ramp | not colour-managed, no constant-luminance desaturation | ray colours outside sRGB clipped per channel | replaced by navette CMF + constant-luminance desaturation toward D65 | `91448fd`; `9bf380` report |
| Porting colour-science's conversions | a licence and a dependency for arithmetic | — | re-derived; McCamy CCT and trapezoidal flux checked against `.references/colour` | C1 report |
| A per-channel clipping path for out-of-gamut colours | hue shifts and a luminance drop | — | desaturate toward white, never clip | C1 report |

### 5.6 Format 1 and ISO 10110

The document format (`taffeta.component/1`, `taffeta.assembly/1`) is spec'd in
`docs/format-1.md`. Its "reference values" are not physical constants but
pinned structural invariants, which is what makes them checkable.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| `.zmx` fixtures that import | 18 of 18 | — | `crates/taffeta-io/tests/tpt_zmx.rs`, `crates/taffeta/tests/import.rs` | `26ce57d` |
| Example documents validating against the JSON Schema 2020-12 files | 8 of 8, plus their DTO serializations | — | `crates/taffeta-io/tests/round_trip.rs`, `schema_alignment.rs` | `82d0140` |
| Negative mutations rejected by the schema | 37 of 37 | — | T7a P2b tests | `c30a9b2` |
| Codes emitted by the strict loader | E001–E025, W001–W009 (documents); E028–E042, W011–W015 (ISO 10110 additions) | exact code, exact path | `crates/taffeta-io/tests/errors.rs` | `82d0140`, `d5b2e4c`, `12aceeb`, `c30a9b2` |
| One code stated in both units (`power_fringes` and `power_nm`, `power_mm` and `radius_mm`) | rejected | exact | `schema_alignment.rs`, `d5b2e4c` | `d5b2e4c` |
| Mixed or incomplete `test_area` | E036; W014 past the clear aperture | exact | `c30a9b2` | `c30a9b2` |
| Slope in `urad/mrad/arcmin/arcsec`, 1d/2d, with a sampling length and interval | E037, E038 on a violation | exact | `c30a9b2` | `c30a9b2` |
| Wavefront `13/` (ISO 10110-14) PV/RMS in nm, single/double pass, target Zernike terms | E039, E040 | exact | `c30a9b2` | `c30a9b2` |
| Coating requirement (ISO 10110-9) R/T/A over a band at an AOI and polarization | E041, E042; W015 on an absorbing face | exact | `c30a9b2` | `c30a9b2` |
| Material scopes (ISO 10110-18): raw blank `00/ 01/ 02/`, assembly `10/ 11/ 12/` | E030 for both striae methods, E031 for `no_requirement` | exact | `12aceeb` | `12aceeb` |
| Texture bands (ISO 10110-8), deprecated `rq_nm` beside `roughness` | E032; W013 and E033 | exact | `12aceeb` | `12aceeb` |
| Chamfer width as a value or a range; protective flag | E034, E035 | exact | `12aceeb` | `12aceeb` |
| Catalogue-scoped glass resolution | exact spelling wins, then case-folded, ties reported at the winning rank | — | `crates/taffeta-io/tests/presets.rs`, `library.rs` | `abfe03c` |
| Cement gap | the bond thickness is the single gap source | — | `crates/taffeta-io/tests/placement.rs` | `82d0140` |
| Authored frames against resolved placement | warning, in position and tilt | — | same | `82d0140` |
| Adding the ISO 10110 fields | existing documents load unchanged; no digest moved | — | all Format 1 tests | `d5b2e4c`, `12aceeb`, `c30a9b2` |

#### Benchmarks

Load cost is not benchmarked; the loaders are not on any measured hot path.
The one cost number in the Format 1 line is scope: `resolve_placements` and the
schema-alignment test run inside the normal suite.

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| Lenient JSON parsing | a typo becomes a wrong optic, not an error | silent wrong designs | `deny_unknown_fields` with two named escape hatches | `82d0140`, `format-1.md` |
| CSG apertures | drawings carry 2-D shapes | — | 2-D apertures with decenter and obscuration | `format-1.md` §4 |
| Authoring every instance frame | two sources of truth drift invisibly | — | relations resolve placement; authored frames warn | `format-1.md` §1 |
| Absorptance as a coating property | the branch set stops being finite | — | absorption is an interaction | `format-1.md` §3 |
| Parts 2–4 of ISO 10110 (now superseded by Part 18) | would encode withdrawn codes | — | Part 18 scope, recorded in `format-1.md` | `d5b2e4c` |
| Catalogue steps, homogeneity focus term, material scope on assembly documents | deferred (P3) | not loadable yet | recorded as deferred with the reason | `12aceeb`, `c30a9b2` |
| The old string form of the 5/C and 5/L allowances | ambiguous parsing | — | structured form adopted, string form warns W012 | `d5b2e4c` |

### 5.7 Build settings (I1) and PGO

The I1 review ran the whole ignored bench suite in release, with a separate
target directory per variant, two sessions of three interleaved rounds each,
medians per variant, and its own baseline in each session. PGO via `cargo-pgo`
0.3.0, trained on the **normal** test suite (894 tests), never on the benches
it is measured with.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Every pinned result under `x86-64-v3` | all 894 tests pass; FMA rounding moves nothing | exact | whole suite | `64f41cc` |
| Every pinned result under PGO + v3 | all 894 tests pass | exact | whole suite | `64f41cc` |
| Cull cost assertion | cull no dearer than the solver + 10 % | 10 % | `cull_tests::the_cost_of_a_miss_and_of_the_cull` | `02954a7` |
| Roulette look-ahead target-table assertion | keeps its claim; the PGO counter-example is recorded in the report | — | `roulette::the_target_table` | `02954a7` |

#### Benchmarks

Speed against the default release build; above 1 is faster.

| Bench | `codegen-units = 1` | `x86-64-v3` | PGO | PGO + v3 |
|---|---|---|---|---|
| seq Cooke, scalar | 0.87× | 1.01–1.02× | 1.06× | 1.06× |
| seq Cooke, polarized | 0.97× | 0.98–0.99× | 1.09× | 1.04× |
| waveguide polarized pair, scalar | 0.95× | 0.81–1.00× (noisy) | 1.22× | 1.18× |
| waveguide polarized pair, polarized | 0.96× | 1.03–1.04× | 1.14× | 1.21× |
| Fresnel slab | 0.98× | 1.03–1.05× | 1.17× | 1.20× |
| cascade, default search | 1.01× | 1.12× | 1.10× | 1.26× |
| 40-mirror cascade, tree | 1.03× | 1.13–1.14× | 1.16× | 1.25× |
| facet array, deterministic 1e-6 | 0.96× | 1.06–1.10× | 1.19× | **1.34×** |
| roulette, deterministic | 0.99× | 1.02–1.06× | 1.05× | 1.02× |
| Cooke MTF; Seidel + OPD + Zernike | 1.03×; 1.00× | 0.97–1.06×; 0.96–1.00× | 1.03×; 1.00× | 0.99×; 1.00× |

Source for every row: plan §"Phase I review (I1: build settings)", measured
2026-12-12, commit `64f41cc`.

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| `codegen-units = 1` | 0.87× on the seq trace (−13 %); slows v3 when combined | a loss | **rejected** | plan §"Phase I review (I1)" |
| `lto = "fat"` + `codegen-units = 1` (Phase F) | nothing beyond 2–3 % | a loss | **rejected**; not retried | F1 report |
| `x86-64-v3` in the default profile | needs an AVX2/FMA CPU | would break the baseline wheel and phase comparability | local and bench builds only, `scripts/pgo-v3.sh` | `64f41cc`, `1fc8ce5` |
| PGO in the wheel CI workflow | opt-in script shows 1.103× on one Windows slab workload | manual `pgo` input selects Linux and Windows x86-64 wheel builds | Linux trains inside the manylinux2014 container. The existing matrix tests the wheel artifacts. | [B1 wheel PGO report](pgo-wheel-report.md) |
| Two timing assertions on the edge under faster builds | the far-miss cull cost drops to 19–22 ns, level with the solver; the look-ahead check failed once in six PGO runs | flaky bench claims, not correctness | given stated tolerances (J0) | `02954a7` |
| A scalar-only benchmark under PGO + v3 | 1.00 M rays/s against 1.13 M on the default build, because the profiles weight the packet path | reads as a regression that is not one | documented | plan §"J1a review" |

### 5.8 Python bindings (D, F4, G3, H3, K5/J4)

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Wheel ABI | `cp310-abi3` (one wheel per platform, not per version) | — | `maturin` build in CI (artifacts only) | `86e7533` |
| B1 PGO wheel | 137 Python tests passed on Windows x86-64. Escaped, delivered, and interaction arrays from the slab trace match the baseline wheel. | bit-identical on the slab trace | `scripts/pgo-wheel.sh` and `crates/taffeta-py/tests/` | [B1 wheel PGO report](pgo-wheel-report.md) |
| pytest count, by phase | 38 (D) → 61 (F4) → 65 (G3) → 77 (H3) → 94 (K5) → 105 (the prism builder) → 111 (L1–L5, M2, M3) | all pass | `crates/taffeta-py/tests/` | `86e7533`, `d0c490d`, `e63f13f`, `d1f754b`, `a5a018e`, `c021995`, `e69cf62` |
| `mypy --strict` on the tests and the stub | clean | — | CI and review | same |
| Names in the generated API reference | 127 → 130 (the prism builder) → 152 (the estimators, the maps, M3 weight windows and M2 control variates) | 152 names against 152 stub definitions | `docs/render_api_reference.py` | `a5a018e`, `c021995`, `e69cf62` |
| Footprint cell area in Python | taken from `SourceGrid.pupil` on `trace_source` / `trace_polarized_source`; a raw ray batch without `cell_area_mm2` raises `ValueError` instead of assuming 1 mm² | exact | `tests/test_irradiance.py::test_waveguide_tubes_vs_differentials_and_batches` | `e69cf62` |
| The estimators from Python against the Rust fixtures | Gaussian peak, energy closure and the lower-bound flag; progressive shrink; tubes against differentials on a non-unit `PupilGrid` (absolute interior agreement `< 2 %`) | the Rust tests' tolerances | `tests/test_irradiance.py::test_gaussian_kde_accuracy_energy_closure_and_lower_bound`, `…::test_progressive_kde_converges_and_closes_energy`, `…::test_waveguide_tubes_vs_differentials_and_batches` | `e69cf62` |
| Python numerical results against the Rust fixtures | equal (the packet kernel is called, not re-implemented) | — | `tests/test_sampled_eyebox.py`, `test_sampled_mtf.py` | `a5a018e` |
| A prism traced from Python | the Rust fixture's closed forms to 1e-9: 37.180756° deviation, the π/2 turn, the Dove's inversion; the ledger closes per ray to 1e-12 | 1e-9 | `tests/test_prism.py` (10 tests) | `c021995` |
| Platforms with a wheel | Linux x86_64, Linux aarch64, macOS universal2, Windows | — | artifacts-only CI | `e63f13f` |
| Publishing | nothing published; no token, no `id-token`, no environment in the workflow | — | workflow file | `e63f13f` |

Note (2026-12-20): the wheel's suite count reaches 137 passed at `bd4f01d`
(`test_coating_side.py` 8, `test_facets.py` 11, `test_reweight.py` with
`test_coatings.py` 12) and again at the reweight-stokes branch; §5.25 and §5.28
carry the binding checks.

#### Benchmarks

| Case | Measurement | Baseline | Ratio | Conditions | Source |
|---|---|---|---|---|---|
| Python against Rust, wheel 0.1.0 | 0.98–1.02× | Rust | ≈ 1.0 | release wheel, clean venv | `86e7533`; plan §"Phase E/D review" |
| Python overhead, wheel 0.2.0 | 0.87–0.95× | Rust | < 1.0 (measurement noise) | idle machine | plan §"Phase F review" |
| B1 PGO wheel, 50,000-ray slab trace | 476,054 rays/s median (472,113–483,012) | 431,571 rays/s median (420,683–432,937) | 1.103× | three interleaved pairs, one thread, shared Windows x86-64 machine | [B1 wheel PGO report](pgo-wheel-report.md) |

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| Re-implementing estimators in the Python layer | the packet kernel was already reachable through `Launcher::trace_pupils` and `Mtf::geometric_sampled` | would duplicate physics | binding only | K5 report |
| Publishing to PyPI | the name `taffeta` was unclaimed at the Phase D check | an owner decision | nothing published | plan §"Phase E/D review" |
| The `Detector` tilt in H3 | open since Phase H; H3's 2-D test binned one axis instead | — | closed in K5 (J4 folded in) | plan §"Phase H review"; K5 report |
| `PupilSampling` as a type alias of `PupilPattern` | a nit once `PupilPattern` gained `Sobol` | none | left as is | K4 report |
| Binding J2 | J2 is not on `main` | — | nothing to bind | K5 report |

### 5.9 The viewer (V0–V5)

A side project with its own workspace. It carries no engine benchmark and no
performance claim is made for the engine from it; the colour dashboard's own
captures are the viewer's numbers and are in §5.22.

| Item | Result | Decision | Commit |
|---|---|---|---|
| V0 window + off-screen wgpu viewport | builds and opens | accepted | `b4cbaca` |
| V1 tessellation of optical surfaces into closed lens and plate solids | 5 presets render | accepted | `ffa9849` |
| V2 shading and analytic-surface picking | — | accepted | `3139e8a` |
| V3 sequential ray fans and recorded waveguide paths | — | accepted | `2a21b74` |
| V4 GPUI panels, optical presets, PNG capture | — | accepted | `8c99f61` |
| V5 Zemax standard and even-asphere prescriptions load | — | accepted | `97e29f3` |
| Move to `viewer/` with its own workspace and lock file | `gpui-kit` and `wgpu` never enter the engine build, tests or `Cargo.lock` | accepted | `e5a5943`, `9622248` |
| Ray colours | replaced the hand-made ramp with `taffeta-color` | accepted | `91448fd` |
| V colour dashboard: spectral display through navette, a cancellable hero trace, the heatmaps, u′v′ diagram and summary | the cascade's chroma-only ΔE00 maximum `3.89` against `48.7` full; §5.22 carries the reference values and captures | accepted; the native shell moved to `gpui` 0.2.2 + `gpui-component` 0.5.1 by the owner's decision | `a272d66` |
| Refinement: 2×2 viewports, ray-tracer config pane, docked colour/sources/hero pane, RGB source editor, hero batch table and plot, inspector edits with undo/redo | frame median `3.26 ms` for one maximized cell and `2.51 ms` for four; 64 edits per design; §5.24 carries the tests | accepted | `b07b717` |

Rejected: an `egui` shell (the plan records `gpui-kit` chosen instead, and the
window/render split that follows from it), keeping the viewer crates in
`crates/` (it pulled `gpui-kit` and `wgpu` into the engine's dependency graph
and lock file), and `gpui-kit` 0.13 as the shell once `gpui-px`/`gpui-d3rs`
0.5.10 arrived (they need upstream `gpui` 0.2, which `gpui-pre` 0.3.16 cannot
share; §4.18 has the decision).

### 5.10 Repository tooling and documentation

| Item | Result | Decision | Commit |
|---|---|---|---|
| Rustfmt adoption | `rustfmt.toml` (edition 2024, `max_width = 120`, stable options only), one repo-wide run, nine `#[rustfmt::skip]` attributes on hand-aligned data tables | accepted; listed in `.git-blame-ignore-revs` | `2928962`, `2ed5312` |
| `.gitignore` restored | an unrelated local edit had slipped into the rustfmt commit | fixed | `e83932e` |
| Vendored references moved to `.references/` | the materials database test had been skipping silently since the move; it now runs | fixed | `e5c7a93` |
| `.gitattributes`: shell scripts LF | CRLF breaks bash | fixed | `8a9cb4b` |
| Licence change to MPL-2.0 | upstream MIT notices shipped in `licenses/`; the wheel carries them | accepted by the owner | `f5b5c55` |
| `scripts/pgo-v3.sh` | trains on the normal test suite, retrains when profiles come from another commit, builds into `target/pgo-v3` | accepted | `1fc8ce5` |
| `scripts/pgo-wheel.sh` | trains on the normal test suite and builds a native PGO wheel into `dist` or `$WHEEL_OUT` | opt-in wheel build for baseline x86-64 | [B1 wheel PGO report](pgo-wheel-report.md) |

Rejected: a `#[rustfmt::skip]` on candidate-case tables inside `for … in […]`
heads (stable rustc rejects attributes on expressions, E0658), so those two
tables keep the formatter's layout instead — [`2026-12-13_task-one-shot-rustfmt-adoption-for-taffeta_b9df08.md`](results-data/worker-reports/2026-12-13_task-one-shot-rustfmt-adoption-for-taffeta_b9df08.md).

### 5.11 Light-level maps for the waveguide (L3)

Fixture set: the partial-mirror cascade, the 8-facet array, the 2-D expansion
grating plate (all planar, where M1 is exact), and a curved plate (R = −40 mm)
under a finite-distance point source (d = 10 mm), which M1 refuses by name.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Tube map against unmerged M1 beams, interior cells (> 1 tube width from an edge), three planar benches | agree; edge clearances 0.25 / 0.06 / 0.15 mm | 1e-9 relative | `crates/taffeta-waveguide/tests/irradiance_tubes.rs::planar_benches_agree_with_m1_to_1e_9_in_interior_and_conserve_energy` | `0c3a228` |
| Map + margins + outside + unmeshed against the delivered detector energy | equal (9.99e-16 on the 40-facet cascade) | 1e-12 | same; `…::forty_facet_cascade_reports_sheets_torn_tubes_and_closes_energy` | `0c3a228` |
| 40-facet cascade sheet bookkeeping | 89 sheets, torn tubes > 0 at the facet cuts | — | `…::forty_facet_cascade_reports_sheets_torn_tubes_and_closes_energy` | `0c3a228` |
| Pupil-disc sweep from the tube map against the M1 beams, five positions | agree | RMS < 0.08 | `check_planar_against_m1` in the same file | `0c3a228` |
| Path key against recorded step sequences (partial-mirror cascade, 8-facet array) | no collision, one key per step sequence, ≥ 4 distinct paths | exact | `…::path_key_matches_recorded_step_sequences_on_cascade_and_facet_array` | `0c3a228` |
| `Square` / `Disc` / custom pupil topologies through `Eyebox::irradiance_map` | rectangular mesh; hexapolar with 6·rings² triangles; Delaunay for a custom set | exact | `…::pupil_topologies_and_binning_work_through_eyebox_irradiance_map` | `0c3a228` |
| Curved plate + point source against a 1e7-ray roulette reference, interior cells | 2 196 of 2 304 inside the 95 % CI (95.31 %; 94.92 % on z = 1.96; with the seeds since 0.2.1 94.62 % and 94.44 %), binomial σ = 0.454 % | ≥ 95 % − 2σ (94.09 %) | `…::l3_validation_and_cost_benches` | `0c3a228` |
| M1 against that scene | refuses, naming the reason | exact | `…::m1_refuses_curved_plate_and_point_source_by_name_while_l3_maps_both` | `0c3a228` |
| Caustic fold on the curved plate | warned; flipped tubes and flipped energy > 0 | — | `…::curved_plate_caustic_fold_is_detected_and_reported` | `0c3a228` |
| Tube map at 1, 4 and 8 threads | bit-identical values, energy, sheet count and fold report | exact | `…::tube_map_is_bit_identical_across_1_4_and_8_threads` | `0c3a228` |

Note (2026-12-20): the 40-facet sheet bookkeeping row above was measured on the
pre-fix coupler launch. On the corrected launch the 12² fixture gives 30 sheets
for 30 delivered path keys (66 at 24²), and the test now checks
`sheet_count == paths.len()`; §5.26 has the table.

#### Benchmarks

Both benches are `#[ignore]`d. Reproduce with
`cargo test --release -p taffeta-waveguide --test irradiance_tubes l3_validation_and_cost_benches -- --ignored --nocapture --test-threads=1`
and the same for `path_key_hot_path_bench`.

| Case | Measurement | Baseline | Ratio | Conditions | Source |
|---|---|---|---|---|---|
| 64×64 facet-array map cost | 7.07 % of the trace at 32 threads, 1.93 % at 1 | — | — | median of 3, `l3_validation_and_cost_benches` | L3 report |
| Path-key cost, trace only, 1 thread: 8-facet 64×64 map / 2-D plate 64×64 map / 8-facet roulette 50 k | +2.42 % / +3.59 % / +0.68 % before, −0.49 % / −0.12 % / +0.68 % after | — | — | median of 3 quiet interleaved pairs, `path_key_hot_path_bench` | L3 follow-up report |
| Curved-plate CI run | 100 batches × 10⁵ rays = 1e7 rays, 2 304 interior cells, 0 edge cells, 0 folds | — | — | release, `--ignored` | L3 follow-up report |

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| Sheets by recording every `PathRecord` | one allocation per branched ray; recording is off by default (`TraceConfig::max_paths`) | a recording cost on every map | a 64-bit incremental `path_key` on each `DetectorHit` instead | `0c3a228`; `path.rs` |
| Resolving the surface region in a second classification pass | +2.42 % and +3.59 % of the trace | the key would tax every trace | `SceneSurface::is_regional` skip plus `Interaction::interact_with_region`, one scan | L3 follow-up report |
| A temporary `cfg` switch used for the A/B | — | not shippable | removed before the commit | L3 follow-up report |
| A 95 % CI from 20 batches and z = 1.96 | nominal 93.5 % (df = 19), measured 93.8 % | the first coverage figure described the error bar, not the map | 100 batches of 10⁵ rays and a t quantile; the assertion now uses t | L3 reports; plan §"Review notes (2026-12-13, later)" |
| M1 as the waveguide answer everywhere | refuses a curved face and a finite-distance point source by name | — | tubes cover both; M1 stays the planar reference | `0c3a228` |

### 5.12 Control variates for the stochastic runs (M2)

Fixture: the H2 40-facet polarized array (a reduced copy for the fast tests),
plus a curved-vs-planar cavity pair for the common-random-numbers tier. The
control expectation comes from M1 beams, an L3 tube map, or a deterministic
trace, and must match the stochastic control term exactly in coatings, cutoffs,
walls, detector grid and the sub-bin rule.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Variance ratio on the H2 array, four metrics (efficiency, map RMS, nine-point, CV jackknife; min/max dropped 2026-12-24, see [Rust CI](rust-ci-report.md)) | ≥ 10× on each, for β = 1 and for pilot-optimal β | 10× | `crates/taffeta-waveguide/tests/control_variates.rs::shared_path_cv_reduces_variance_by_at_least_10x_on_h2_facet_array` | `03b6244` |
| Target equal to control | zero variance | exact | `…::shared_path_cv_has_zero_variance_when_target_equals_control` | `03b6244` |
| Brewster's angle, where the polarized weight is zero and the scalar one is not | unbiased (defensive 50/50 mixture) | 3 SE | `…::brewster_angle_control_weight_remains_unbiased` | `03b6244` |
| 256-seed unbiasedness, reduced H2 | within 0.75σ of a 1e7-ray plain reference | 3 SE on efficiency, 3.5 SE per cell | `…::shared_path_cv_is_unbiased_over_256_seeds_on_reduced_h2`; `m2_bench_unbiasedness_256_seeds_vs_10m_reference` | `03b6244` |
| CV loop against the polarized loop, 196 cases (deterministic + 24 seeds × 2 sampling policies × 2 cutoff policies × 2 fixtures) | bit-for-bit: every ledger bucket, interaction count and detector hit, all four Stokes components | exact | `…::cv_loop_matches_polarized_loop_bit_for_bit` | `03b6244` |
| Control map against M1 `None` and `Auto` | matches; a mismatch errors loudly | — | `…::control_g_matches_m1_none_and_auto_and_detects_mismatch_loudly` | `03b6244` |
| L3 tube control map on a curved plate M1 refuses | works, and the variance ratio clears 50× on efficiency and on map RMS | > 50×, plus the M1 refusal | `…::l3_tube_control_map_works_on_curved_plate_m1_refuses` | `03b6244` |
| CRN curved against planar, 256 seeds | correlates, z = 0.51 | 3.5 SE | `…::crn_curved_vs_planar_correlates_and_stays_unbiased`; `m2_bench_crn_curved_vs_planar_256_seeds` | `03b6244` |
| Mismatched sub-bin or grid shape | rejected by validation | exact | `…::cv_validates_inputs_and_rejects_mismatched_sub_bin_or_shapes` | `03b6244` |

#### Benchmarks

H2 40-facet polarized array, equal ray count, release, median of 3,
`--test-threads=1`. Every row is an `#[ignore]`d bench in
`crates/taffeta-waveguide/tests/control_variates.rs`; reproduce with, for
example,
`cargo test --release -p taffeta-waveguide --test control_variates m2_bench_h2_polarized_facet_array_variance_and_overhead -- --ignored --nocapture --test-threads=1`.

| Case | Measurement | Baseline | Ratio | Conditions | Source |
|---|---|---|---|---|---|
| Efficiency variance reduction (s/p) | 149.8× / 279.3× | 1× (plain) | — | post-drift-fix | commit `03b6244`; `m2_bench_h2_polarized_facet_array_variance_and_overhead` |
| Map RMS variance reduction (s/p) | 43.1× / 206.5× | — | — | same | same |
| Per-ray time | 0.952× | — | — | same | M2 follow-up report |
| Wall clock to 0.2 % RMS, including the M1 control build | 1.47× faster than plain | — | 1.47× | release | commit `03b6244`; M2 report |
| Wall clock to 0.2 % RMS, excluding the build | 29.5× faster than plain | — | 29.5× | release | same |
| First round, before the drift fix: efficiency, map RMS, min/max, nine-point, jackknife | 133.8×/150.5×, 30.8×/53.8×, 45.5×/161.1×, 13.6×/39.1×, 22.3×/54.4× at 0.934× per-ray time | — | — | superseded by the rows above | M2 report |
| CRN, curved against planar | 1.2–2.1× | — | z = 0.51, 256 seeds | `m2_bench_crn_curved_vs_planar_256_seeds` | M2 report |
| No regression on the plain paths | within noise | — | median of 3 | `m2_bench_no_regression_throughput` | M2 report |

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| Tracing the target and the control separately | the two would not share branch choices | little correlation, so little variance reduction | one path carrying both weights | `cv.rs` module docs |
| The 50/50 defensive mixture on every draw | unbiased but noisier where it is unnecessary | — | only where `f < 1e-12·g` (Brewster's angle) | M2 follow-up report |
| Pilot-optimal β fitted on the measured batches | biased | an optimistic variance ratio | pilot batches discarded before the estimate | `CvCoefficient::PilotOptimal` docs |
| Merging the CV loop into `trace_polarized_loop` | would put a second weight on the polarized hot path and risk a silent fork | — | separate loop plus a bit-for-bit drift guard | M2 follow-up report |
| The drift itself: an RNG-order divergence between the two loops | caught by the guard; the loops were then aligned (draw probabilities and RNG consumption) | the pre-fix variance ratios were re-measured | fixed, and the guard kept | plan §"Review notes (2026-12-13, later)"; M2 follow-up report |
| Python bindings for the CV entry points | deferred as specified | not reachable from Python | nothing bound | M2 report |

### 5.13 Weight windows (M3)

Fixture set: the 40-facet array, the 2-D facet array, the 2-D expansion plate
(all scalar), and the polarized H2 40-facet array for the stacking test. All
M3 rows are opt-in; the default loops are compiled out and bit-identical.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| 256-seed unbiasedness, 40-facet array | scalar 1.39 SE, S0 1.55 SE, S1/S2/S3 0.55/0.45/1.01 SE | 3 SE | `crates/taffeta-waveguide/tests/weight_window.rs::unbiased_256_seeds_scalar_and_stokes_on_40_facet_array` | `1e3dcee` |
| … 2-D expansion plate | scalar 2.90 SE, S0 2.90 SE, S1/S2/S3 0.06/0.26/0.73 SE | 3 SE | `…::unbiased_256_seeds_scalar_and_stokes_on_2d_plate` | `1e3dcee` |

Note (2026-12-20): the 40-facet Stokes row above was taken in per-hit incidence
bases. The check is now `unbiased_scalar_and_stokes_on_40_facet_array`, uses 512
seeds for S1–S3 and sums in detector axes, reading S1/S2/S3 `1.04 / 0.52 / 0.49 SE`
(scalar `1.82 SE` and S0 `2.04 SE` stay at 256 seeds); §5.28 has the correction.
| Adversarial importance table with `max_splits = 2` | scalar 1.18 SE; 15.10 mean splits per ray, 15 maximum, 3 780 cap hits recorded | 3 SE, cap enforced | `…::adversarial_importance_stays_unbiased_and_records_split_cap` | `1e3dcee` |
| M1 adjoint importance against a brute-force forward + backprop reference; refuses a curved scene | launch importance to 1e-10, ≥ 4 per-entry values to 1e-9; the refusal is by name | 1e-10 / 1e-9 | `…::m1_adjoint_importance_matches_bruteforce_and_refuses_curved` | `1e3dcee` |
| Splitting at different thread counts | identical results | exact | `…::weight_window_splitting_is_thread_count_independent` | `1e3dcee` |
| CV loop with a window applied | matches the polarized loop, unbiased | 3 SE | `…::cv_loop_matches_polarized_with_weight_window_and_is_unbiased` | `1e3dcee` |
| Default loops with the window off | ledger digests unchanged | exact | `crates/taffeta-waveguide/tests/ledger.rs::the_scalar_ledgers_are_bit_identical_to_the_recorded_ones`, `…::the_polarized_trace_is_bit_identical_to_the_recorded_one` | `1e3dcee` |
| `TraceConfig` | unchanged, all fields `Copy`; the window lives on `Tracer::with_weight_window` | — | three test files at zero diff | `1e3dcee` |
| Window defaults | `DEFAULT_WINDOW_SIZE = 50.0`, `DEFAULT_MAX_SPLITS = 8`, `DEFAULT_MIN_SURVIVAL = 0.1`, target 0.50 × launch importance | — | `crates/taffeta-waveguide/src/weight_window.rs` constants | `1e3dcee` |

#### Benchmarks

Rays to 1 % efficiency / map RMS, batch 25 rays, release, median of 3,
`--test-threads=1`. "Total" includes the importance build, and the figure in
parentheses is that build alone. Every row reproduces a row of the M3 acceptance
report §1a–1c, measured by `…::m3_bench_speed_and_splits`; reproduce with
`cargo test --release -p taffeta-waveguide --test weight_window m3_bench_speed_and_splits -- --ignored --nocapture --test-threads=1`.

| Scene | Method | Rays (median) | Ratio against J3 | Measured RMS | Total (build) | Source |
|---|---|---|---|---|---|---|
| 40 facets | deterministic 1e-7 | 25 | — | 0.580 % | 14.0 ms | acceptance §1a |
| 40 facets | J3 guided | 1 589 | 1× | 0.895 % | 25.2 ms | same |
| 40 facets | M3 beam adjoint | 400 | 3.97× | 0.249 % | 21.3 ms (10.1) | same |
| 40 facets | M3 guide adjoint, pilot 64 | 464 | 3.42× | 0.421 % | 15.7 ms (4.9) | same |
| 2-D facets | deterministic 1e-7 | 25 | — | 0.112 % | 1.6 ms | acceptance §1b |
| 2-D facets | J3 guided | 99 989 | 1× | 1.841 % (0 of 3 met) | 458.6 ms | same |
| 2-D facets | M3 beam adjoint | 5 350 | >18.7× | 0.936 % | 175.1 ms (18.3) | same |
| 2-D facets | M3 guide adjoint | 2 364 | >42× | 0.943 % | 54.9 ms (1.3) | same |
| 2-D plate | deterministic 1e-6 | 25 | — | 0.099 % | 2.4 ms | acceptance §1c |
| 2-D plate | J3 guided | 2 364 | 1× | 0.662 % | 21.2 ms | same |
| 2-D plate | M3 beam adjoint | 400 | 5.91× | 0.226 % | 13.6 ms (2.1) | same |
| 2-D plate | M3 guide adjoint | 464 | 5.09× | 0.059 % | 13.0 ms (2.4) | same |
| 40 facets, uniformity CV | M3 beam adjoint / guide adjoint | 512 / 576 | 4.13× / 3.67× against J3's 2 112 | 0.369 / 0.453 % | 26.6 / 21.3 ms | acceptance §1a |
| 2-D facets, uniformity CV | M3 beam adjoint / guide adjoint | 512 / 576 | 119.6× / 106.3× against J3's 61 248 | 0.333 / 0.348 % | 37.3 / 21.4 ms | acceptance §1b |
| 2-D plate, uniformity CV | M3 beam adjoint / guide adjoint | 512 / 576 | 5.75× / 5.11× against J3's 2 944 | 0.245 / 0.225 % | 16.5 / 12.4 ms | acceptance §1c |

Stacking with M2 on the polarized H2 array (`…::m3_bench_stacking_with_m2`),
Sobol source, batch 64, minimum 8 batches, M1 control build 42.7 ms and M1
adjoint build 9.6 ms:

| Target | Method | Rays | Total | Map RMS | Variance per ray (map) |
|---|---|---|---|---|---|
| 1 % | EyeboxAware (Phase H default) | 1 344 | 27.4 ms | 0.977 % | 1.282e-1 |
| 1 % | J3 guided | 1 664 | 57.9 ms | 0.980 % | 1.583e-1 |
| 1 % | M2 CV alone | 512 | 52.6 ms | 0.071 % | 2.589e-4 |
| 1 % | M3 alone | 512 | 29.7 ms | 0.437 % | 9.799e-3 |
| 1 % | M3 + M2 | 512 | 72.0 ms | 0.011 % | 6.523e-6 |
| 0.2 % | EyeboxAware | 37 952 | 756.4 ms | 0.200 % | 1.516e-1 |
| 0.2 % | M2 CV alone | 512 | 52.5 ms | 0.071 % | 2.589e-4 |
| 0.2 % | M3 alone | 2 624 | 109.3 ms | 0.199 % | 1.030e-2 |
| 0.2 % | M3 + M2 | 512 | 71.3 ms | 0.011 % | 6.523e-6 |

Splitting statistics (`--test-threads=1`; peak pending stack is the largest
worklist seen):

| Scene | Mean splits/ray | Max splits/path | Peak pending stack | Cap hits |
|---|---|---|---|---|
| 40-facet array, scalar | 1.00 | 1 | 51 (~8.2 kB) | 0 |
| 2-D facet array, scalar | 1.00 | 1 | 15 (~2.4 kB) | 0 |
| 2-D expansion plate, scalar | 1.00 | 1 | 6 (~1.0 kB) | 0 |
| Polarized H2 40-facet, CV loop | 1.00 | 1 | 71 (~15.9 kB) | 0 |
| Adversarial 8-facet, `max_splits = 2`, 256 seeds | 15.10 | 15 | 30 (~4.8 kB) | 3 780 |

No regression, A/B against `main` at `03b6244` (release, median of 3):

| Benchmark | `03b6244` | M3 branch | Delta |
|---|---|---|---|
| Deterministic scalar, H2 40-facet, 25 rays at 1e-6 | 6.04 ms | 5.89 ms | −2.5 % |
| Deterministic polarized, same | 10.88 ms | 10.69 ms | −1.7 % |
| EyeboxAware roulette scalar, 2 048 rays | 24.95 ms | 25.14 ms | +0.8 % |
| EyeboxAware roulette polarized, 2 048 rays | 31.79 ms | 31.21 ms | −1.8 % |
| Plain draw, expansion plate | 902.5 k rays/s | 922.5 k rays/s | +2.2 % |
| EyeboxAware, expansion plate | 735.3 k rays/s | 720.5 k rays/s | −2.0 % |
| Deterministic, expansion plate | 759.9 k rays/s | 796.2 k rays/s | +4.8 % |

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| Splitting as the source of the gain | 1.00 mean and 1 maximum splits per path on all three scenes; the adversarial table is the only place it fires | all of the speed-up is roulette | splitting kept (exact, idle) | commit `1e3dcee`; acceptance §3 |
| Carrying the window in `TraceConfig` | would have stopped `TraceConfig` being `Copy`, and three test files had been edited to accommodate it | a public break | `Tracer::with_weight_window`; all three files reverted to zero diff | acceptance §5 |
| A runtime branch in the default trace loops | — | would tax every run | const-generic, compiled out; A/B within noise | commit `1e3dcee`; acceptance §4 |
| Per-copy RNG taken from a shared stream | results would depend on the split order | not reproducible across thread counts | `Rng::split_seed(sample id, copy)` | `weight_window.rs`; acceptance §3 |
| The 2-D plate's 256-seed bias | 2.90 SE against the 3 SE gate | within the gate, close to it | recorded as a watch item in §6 | acceptance §2 |
| M3 as the wall-clock winner everywhere | M2 CV alone is faster at 1 % and 0.2 % (52.6 ms against 72.0 ms) because the control build is cheaper than the adjoint build | the two are not interchangeable | M3 + M2 wins on variance per ray (39×) and in wall clock below ~0.05 % | acceptance §1d; commit `1e3dcee` |

### 5.15 Ray differentials (L4)

Fixture set: a tilted conic/asphere/biconic chain checked against an independent
2×2 wavefront-curvature transport (Zhao and Burge 2010; Kneisly 1964), a
4-surface chain (tilted biconic, tilted linear grating, curved radial diffractive
lens, tilted detector) for the finite-difference convergence, a defocused f/40
plano-convex singlet for the tube comparison, the planar 4-mirror cascade for
M1, and the H2 8-facet array for the polarized coverage.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Analytic shape operator against the finite-difference fallback, all 12 built-in shapes | 1e-7–1e-8 relative; `‖S − Sᵀ‖ < 1e-13`, `‖S·n‖ < 1e-13` | 1e-13 (symmetry and normal), 1e-7 (agreement) | `crates/taffeta-core/tests/differentials.rs::shape_operator_analytic_matches_finite_difference_all_geometries` | `11c9f60` |
| Generalized Coddington against the differential intensity law, tilted conic / asphere / biconic chains, collimated and point source | `< 1e-10` relative | 1e-10 | `…::generalized_coddington_tilted_off_axis_conic_asphere_biconic` | `11c9f60` |
| Whole-ray central finite differences, 4-surface chain | `dp` 1.713e-5 → 1.541e-11 over `h` = 1 … 1e-3 mm (100.4×, 110.7× per decade); `dd` 4.391e-7 → 1.590e-12 | `O(h²)` asserted per decade | `…::finite_difference_o_h2_convergence_table` | `11c9f60` |
| `ThinLens` closed-form focus, `f = 50 mm` | stigmatic at `z = 50.0 mm` on and off axis (`du = dv = 0`, `det = 0`, sign reversing through the focus); a 15°-tilted lens focuses at `f / cos 15°`; tilted pair at `O(h²)`, `< 1e-9` on `dp` and `< 1e-10` on `dd` | 1e-9 / 1e-10 | `…::thin_lens_matches_finite_differences_and_focuses_at_f` | `11c9f60` |
| An unknown direction-changing `Transmitted` branch | `valid = false`, excluded from splatting, counted in `invalid_rays` / `invalid_energy`, warned | exact | `…::unknown_direction_changing_transmitted_branch_marks_differential_invalid` | `11c9f60` |
| Cubic fold (`x → x − x³/48`, fold at 2.67 mm) | every ray with `\|x\| > 4.0` flagged `folded`, none below; caustic peak at 2.67 mm with `folds.warn = true` | exact | `…::cubic_fold_flags_each_folded_ray` | `11c9f60` |
| Energy closure across interior, boundary-straddling, off-grid, sub-cell/focus, degenerate 1-D caustic, grazing and invalidated footprints | `map.energy() + outside + invalid == hit_energy` | 1e-12 relative | `…::energy_conservation_gaussian_and_epanechnikov_all_regimes` | `11c9f60` |
| Differentials against `RayTubes`, f/40 singlet, 40×40 grid | Gaussian 0.0884 % RMS / 0.1811 % max over 268 interior cells; Epanechnikov 0.9924 / 1.9319 % over 192; energy imbalance `< 1e-12` | within 1 % | `crates/taffeta-seq/tests/differentials.rs::singlet_differentials_match_ray_tubes_within_one_percent` | `11c9f60` |
| Planar 4-mirror cascade against the M1 `BeamTracer`, interior cells | 0.0000 %, total also 0.0000 % (400 cells) | 1e-9 | `crates/taffeta-waveguide/tests/differentials.rs::planar_plate_differentials_match_m1_beam_map` | `11c9f60` |
| Scalar roulette differentials, 50 seeds × 100 batches × 256 Sobol rays, against the 10⁷-ray binned `0.499793` | 48/50 = 96.0 % energy coverage; 1 034/1 100 = 94.0 % interior cells | ≥ 95 % − 2σ | `…::roulette_differentials_ci_and_coverage_over_seeds` | `11c9f60` |
| M3 weight windows with a Sobol `StochasticSource` | mean energy `1.000000` (the M1 value, exactly) | — | `…::weight_window_and_sobol_differential_map` | `11c9f60` |
| Polarized against scalar differential maps, H / V / RCP, deterministic and roulette, polarization-independent coatings | `< 1e-12` | 1e-12 | `…::polarized_and_scalar_differential_maps_agree_on_polarization_independent_scene` | `11c9f60` |
| Polarized H2 8-facet array (SiO₂ `NavetteCoating`), 30 seeds × 100 batches × 128 Sobol rays, against the 10⁷-ray polarized binned `0.683437` | mean `0.683410`, 28/30 = 93.3 % 95 % t-CI coverage | ≥ 95 % − 2σ | `…::polarized_h2_facet_array_differentials_match_roulette_ci`; the reference from the `#[ignore]`d `…::bench_polarized_h2_10m_reference` | `11c9f60` |

Note (2026-12-20): the deterministic reference in the H2 row above was a
16 × 16 tensor grid aliased by facet path cuts. The test now uses a
16,384-point fixed Sobol reference (`det = 0.135580`) against roulette
`0.137300 ± 0.001287` (`rel = 1.269 %`); §5.26 has the sweep and the correction.

#### Benchmarks

All release, `--test-threads=1`, medians of 10 interleaved runs with two warmups
unless the row says otherwise.

| Case | Measurement | Baseline | Ratio | Conditions | Source |
|---|---|---|---|---|---|
| Reduced 6-f64 launch state against always-full 12-f64 | 15.12 ms `[14.87..15.62]` | 21.65 ms `[21.17..21.98]` | 1.43× faster reduced | 200 k rays × 20 planar bounces, `…::bench_reduced_vs_full_representation` | L4 report §1 |
| `taffeta-seq` singlet, 3 169 rays, differentials on | trace 2.338 ms `[2.312..2.464]`, estimator 0.126 ms `[0.119..0.239]` | packet 0.579 ms, scalar 1.815 ms | 1.29× the scalar trace | `…::bench_seq_differentials_overhead_and_packet_ab` | L4 report §4 |
| `taffeta-waveguide` expansion plate, 4 096 rays | trace 1.634 ms `[1.580..1.912]`, estimator 0.158 ms `[0.151..0.205]` | 1.450 ms `[1.365..2.167]` off | 1.13× | `…::bench_waveguide_differentials_and_10m_reference` | L4 report §4 |
| Off path, `main` `c021995` against the rebased branch, H2 40-facet deterministic scalar / roulette scalar / roulette polarized | 1.981 → 1.860 / 3.986 → 3.288 / 5.562 → 5.661 ms | — | −6.12 % / −17.52 % / +1.78 % | interleaved 10 runs, identical compiled harness binaries | L4 report §3 |
| Off path, H2 40-facet and 2-D plate, remaining rows | 2.300 → 2.194 (det. scalar), 2.245 → 2.097 (roulette scalar), 3.313 → 3.418 (det. polarized), 3.156 → 3.144 (seq scalar), 0.982 → 0.994 (seq packet) | — | −4.61 % / −6.60 % / +3.19 % / −0.38 % / +1.24 % | same session | L4 report §3 |

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| Footprint on `DetectorHit`, all const-generic arms in `trace.rs` | +6–13 % on the waveguide off path, +6.8 % on seq scalar | a regression on code that had not changed | separate CGUs (`differential.rs`, `trace_diff.rs`), footprints boxed on `TraceResult`; all 8 rows back within noise | L4 report §5 |
| `ThinLens` passed through unchanged | the `−dp/f` term was missing, so the footprint was wrong and valid-looking | silent, on every lens | exact local tangent map plus the refusal for other deflectors | review report; §3.8 |
| Unpolarized-only differential propagation | no polarized arm on the waveguide loop | half the stochastic scenes uncovered | `const DIFFERENTIALS: bool` on `trace_polarized_loop`, 28/30 coverage | review report |
| Epanechnikov as the default kernel | 1–3 % lattice ripple on regular grids from the boundary slope discontinuity | 11× worse RMS than Gaussian (0.9924 % against 0.0884 %) | Gaussian default, Epanechnikov opt-in | L4 report §5 |
| The 48-byte `Option<Footprint2D>` kept for convenience | the only thing that made the layout readable | +6–13 % | removed; the footprint lives in a side vector | L4 report §5 |
| One seed shared by `StochasticSource` and `TraceConfig::roulette` | the pupil draw and the first roulette draw correlate | a coverage test that passes for the wrong reason | hash or salt the roulette seed against the source seed | L4 report §5 |
| The −17.5 % roulette-scalar "speed-up" | one of eight A/B rows, with an overlapping range | nothing reproducible behind it | **not claimed**; §7 records it | L4 report §3 |

### 5.16 Adaptive KDE (L5)

Fixture set: a Gaussian beam (`σ = 2 mm`, peak at `(1, 0)` mm) on a 65×65 grid at
`dx = 0.25` mm with scattered hits, the L2 flat-top-with-a-bore target on its own
grids, and a uniform `[0, 10]²` beam for the boundary handling.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Gaussian peak error at 10² / 10³ / 10⁴ / 10⁵ hits, `BandwidthRule::Knn` | `\|err\|` 15.30 / 6.73 / 2.83 / 2.00 %, signed −8.41 / −4.78 / −1.17 / −1.50 %, RMS 7.23 / 3.51 / 1.73 / 0.80 % | target table, averaged over 16 / 12 / 6 / 3 seeds | `crates/taffeta-core/tests/kde.rs::gaussian_beam_adaptive_kde_beats_fixed_silverman_and_converges` | `e69cf62` |
| Same, `BandwidthRule::Abramson` | signed −0.76 / +1.86 / +1.55 / −0.33 %, `\|err\|` 14.56 / 6.49 / 2.51 / 1.71 %, RMS 6.88 / 3.30 / 1.69 / 0.89 % | same | same test | `e69cf62` |
| Same, `FixedSilverman(1.0)` and opossum's own fixed rule | 8.86 / 7.36 / 3.55 / 2.46 % (−8.86 … −2.46 %) against 33 / 17 / 7 % | the baseline the 2.1–2.7× is stated against | same test | `e69cf62` |
| Progressive peak bias at 1 024 passes (`α = 0.7`), against `bias₁ · mean(s_p²)` | −1.97 % ± 0.08 % against −1.93 % predicted; `bias₁ = −9.89 % ± 0.25 %` over 2 048 seeds; `map.peak()` −1.93 % ± 0.08 %; RMS 0.73 % | within 0.5 SE of the prediction | `…::progressive_kde_1024_passes_knaus_zwicker_table` (`#[ignore]`d) | `e69cf62` |
| The shrink sequence, `mean(s_p²)` at 1 / 4 / 16 / 64 / 256 / 1 024 passes | 1.0000 / 0.8307 / 0.6203 / 0.4334 / 0.2930 / 0.1952 | — | same test | `e69cf62` |
| Boundary handling, uniform `[0, 10]²` beam, 20 k hits | `Reflect`: edge mean 0.9864 against an interior 1.0035; `Renormalize`: edge 0.7601 | zero leakage both ways | `…::boundary_handling_prevents_edge_dimming_and_energy_leakage` | `e69cf62` |
| Energy closure, empty / single-hit / coincident / corner / edge / off-grid / 10⁵ hits / progressive passes | `map.energy() + outside_energy` equals the hit energy | 1e-12 (Neumaier sums leave `< 1e-14`) | `…::energy_conservation_edge_cases` | `e69cf62` |
| Peak as a lower bound | `peak_is_lower_bound = true` and a diagnostic warning on every `AdaptiveKde` and `ProgressiveKde` map | exact | `…::gaussian_beam_adaptive_kde_beats_fixed_silverman_and_converges`, `…::energy_conservation_edge_cases` | `e69cf62` |
| Flat-top with a bore, fair `14×14` grid at `dx = 1.6 mm` (`~10` hits/cell) | `Binning-CIC`: edge radius 3.3045 mm, edge error 0.3955 mm, 2.480 % peak and 1.653 % mean bore leakage | — | `…::flat_top_bore_comparison_kde_vs_tubes_and_differentials` | `e69cf62` |
| Same bore on the `221×221` continuous grid at `dx = 0.1 mm` | `RayTubes` 3.7500 mm / 0.0500 mm error, 0.000 % leakage; `DifferentialEstimator` 3.7500 / 0.0500, 7.820 % peak / 0.488 % mean; `KDE-Abramson` 3.5500 / 0.1500, 43.345 / 26.682 %; `KDE-kNN` 2.6500 / 1.0500, 57.029 / 45.990 % | — | same test | `e69cf62` |
| Thread-count independence, `Knn` / `Abramson` / `Renormalize` at 1, 4 and 8 rayon threads | bit-identical `values`, `energy()`, `outside_energy` | exact | `…::adaptive_kde_is_bit_identical_across_1_4_and_8_threads` | `e69cf62` |
| Python: estimators and maps bound | 111 pytest, 152 exported names and 152 stub definitions, `mypy --strict` clean on 15 files | all pass | `crates/taffeta-py/tests/test_irradiance.py` (5 tests) and the rest of `tests/` | `e69cf62` |

#### Benchmarks

The cost bench is `#[ignore]`d; release, median of 3, `--test-threads=1`, on the
65×65 Gaussian scene, reproduced with
`cargo test --release -p taffeta-core --test kde kde_cost_benchmark_1e4_to_1e6 -- --ignored --nocapture --test-threads=1`.

| Case | Measurement | Baseline | Ratio | Conditions | Source |
|---|---|---|---|---|---|
| 10 000 hits | binning 0.13 ms, differentials 0.45, tubes 0.66, Abramson 1.95, k-NN 3.08 | — | — | `…::kde_cost_benchmark_1e4_to_1e6` | L5 report §2.5 |
| 99 856 hits | binning 1.30 ms, differentials 2.73, tubes 5.13, Abramson 13.83, k-NN 24.10 | — | 1.7× Abramson against k-NN | same | L5 report §2.5 |
| 1 000 000 hits | binning 13.57 ms, differentials 28.46, tubes 50.30, Abramson 129.84, k-NN 270.87 | — | 2.1× Abramson against k-NN | same | L5 report §2.5 |
| Progressive verification | 128 seeds × 1 024 passes of 256 hits | a single seed × 64 passes | the `#[ignore]`d table | release, `--test-threads=1` | L5 report §2.2 |
| Python against the Rust fixtures | the same peaks and closures to the tests' tolerances | — | — | rebuilt wheel | L5 report §4 |

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| Raw `k`-nearest-neighbour bandwidth, `h_i ∝ d_k` | +8.8 % peak overshoot at 10⁴ hits: a random dense patch shrinks its own `d_k` and raises its own kernel | the rule would have been seen as noise, not adaptivity | RMS neighbour distance with square-root damping: 2.83 % at 10⁴ | L5 report §5 |
| Naive float accumulation | drifted 1.91e-12 at 10⁵ hits, which trips the 1e-12 closure gate | a failed gate on correct code | Neumaier compensated sums, `< 1e-14` | L5 report §5 |
| `Renormalize` as the default boundary rule | the `ln 2 ≈ 0.693` edge-density limit, measured 0.760 | a visibly dim edge on a uniform beam | `Reflect` is the default; `Renormalize` stays opt-in | L5 report §5 |
| kiddo with its default features | about 30 crates, `tracing` and `windows-sys` among them | an engine build that carries a logging stack for an optional estimator | `default-features = false`, pinned 5.3.3, both `NOTICE.md` files updated | L5 report §1.1 |
| `BandwidthRule::Knn` for weighted clouds | adapts to hit density, not to weight | wide roulette weights would be smoothed as if equal | `Abramson` (energy-weighted pilot) or `DifferentialEstimator` | L5 report §5 |
| A KDE asked to draw a sharp bore | 43.3 % peak / 26.7 % mean leakage (Abramson), 57.0 / 46.0 % (k-NN) | the dark region fills in | route bores and apertures to tubes (grid) or differentials (stochastic); §6 keeps it open | L5 report §2.3 |
| The flat-top binning row on the `0.1 mm` grid | ray spacing 0.5 mm leaves 96 % of cells empty, so the row measured under-sampling, not the estimator | a wrong verdict on binning at 3 000 % of the fair error | re-run on the L2 `1.6 mm` grid: 0.3955 mm edge error, 1.653 % mean leakage | review report |
| A single-seed 64-pass progressive table | read as "the peak does not converge" | a wrong conclusion about the estimator | 128 seeds × 1 024 passes; the peak does converge, to −1.97 % ± 0.08 % | review report; §7 |
| The Hachisuka et al. 2008 citation for the whole method | the average-of-passes formulation is Knaus and Zwicker 2011 | the wrong paper for the bias statement | both cited, each for its own half | review report; §7 |

### 5.18 Hero wavelengths and the multi-line spectral source

Fixture set: a free-space detector behind a D65 `SpectralSource`, a graded TiO2
partial-mirror cascade run non-dispersive (glass `n = 1.52`) and again with a
dispersive N-BK7 glass, an N-SF11 equilateral prism for the unbiasedness rows, a
four-mirror N-BK7 cascade for the termination count, two `0.05 nm` laser-line
fixtures (one line, and a 3-line RGB set), and four drift fixtures (`cascade`,
`facet_array`, `expansion_plate`, `prism`) for the guard against `Tracer::trace`.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Closed-form visible pdf, integral over 360–830 nm | `<1e-10` (Simpson at 0.1 nm) | 1e-6 | `crates/taffeta-core/src/sampling/hero.rs::tests::visible_pdf_integrates_to_one_on_360_to_830` | `092b8c5` |
| Closed-form inverse CDF, round trip | `<1e-12` in `u`, `<1e-9` in λ across 360–830 nm | 1e-9 | `…::tests::visible_inverse_cdf_round_trips_to_1e_9` | `092b8c5` |
| The density against pbrt's `VisibleWavelengthsPDF`, 10 points | `<1e-6` relative at all ten | 1e-6 | `…::tests::visible_pdf_matches_pbrt_at_10_points` | `092b8c5` |
| pbrt's `TerminateSecondary` weight rule, applied once | `4×` the hero's `inv_pdf`, companions `0`, a second call a no-op | 1e-12 | `…::tests::terminate_secondary_applies_pbrt_weight_rule_once` | `092b8c5` |
| `SpectralSource` weights, all five shapes | sum `1 ± 1e-14` | 1e-14 | `crates/taffeta-core/src/sampling/spectral.rs::tests::discrete_samples_weights_sum_to_one_and_converge_to_continuous_moments` | `092b8c5` |
| `EqualPower` moments against the continuous density, `n = 600` | mean `<1e-3 nm`, variance `<1e-3` relative | 1e-3 | same | `092b8c5` |
| Gaussian FWHM, Lorentzian truncation, split-Gaussian peak, skew-normal limit at `α = 0` | FWHM `<1e-4` relative; peak strictly at `centre_nm`; skew reduces to the Gaussian | 1e-4 | `…::tests::gaussian_line_reproduces_analytic_fwhm_mean_and_variance`, `…::lorentzian_line_reproduces_analytic_fwhm_and_truncates`, `…::split_gaussian_keeps_peak_at_centre_and_is_asymmetric`, `…::skew_normal_reduces_to_gaussian_at_zero_and_skews_smoothly` | `092b8c5` |
| Invalid input (zero FWHM, empty line set, negative weight) | rejected | exact | `…::tests::spectral_source_rejects_invalid_inputs` | `092b8c5` |
| Narrow lines: one `0.05 nm` line and a 3-line RGB set | `<1e-6` against `lines_to_xyz`; per channel `<2e-5` at `16 384×4` Sobol | 1e-6 | `crates/taffeta-waveguide/tests/hero.rs::narrow_laser_lines_product_density_matches_lines_to_xyz` | `092b8c5` |
| D65 xy with `256 × 4` hero and the product density | `rms_xy = 7.71e-5` (exact `0.312727, 0.329023`) | 1e-4 | `…::product_density_d65_reproduces_xy_with_256_samples_and_beats_uniform_by_10x` | `092b8c5` |
| Prism unbiasedness, `Terminate` and `Split` | every illuminated cell `<3σ` against independent per-ray λ (N-SF11 equilateral) | 3σ | `…::prism_unbiasedness_terminate_and_split_within_3_sigma` | `092b8c5` |
| Branch-aware termination, N-BK7 four-mirror cascade | `4 == 4` terminations per bundle, equal to the refraction events | exact | `…::branch_aware_termination_on_dispersive_cascade` | `092b8c5` |
| M1 quadrature against hero, and against a 1 000-point sum | `<3σ` vs hero; `<1e-9` vs the 1 000-point sum | 1e-9 | `…::m1_quadrature_matches_hero_within_3_sigma_and_1000_point_sum_to_1e_9` | `092b8c5` |
| Polarized hero against scalar, with roulette and M3 weight windows | `<1e-12` on ideal splitters; unbiased with M3 | 1e-12 | `…::polarized_hero_matches_scalar_and_supports_roulette_and_weight_windows` | `092b8c5` |
| Drift guard: monochromatic hero against `Tracer::trace` and `trace_polarized`, four fixtures | exact `<1e-12` on the ledger and the hits; `<3.5σ` unbiased and `<1e-11` ledger closure under `RussianRoulette` | 1e-12 | `…::monochromatic_hero_drift_guard_across_four_fixtures` | `092b8c5` |
| Determinism at 1, 4 and 8 rayon threads | bit-identical `to_bits()`, scalar and polarized | exact | `…::hero_determinism_bit_identical_at_1_4_8_threads` | `092b8c5` |
| L4 ray differentials asked of a hero trace | `Error::InvalidParameter`, scalar and polarized | exact | `…::hero_refuses_differentials_clearly` | `092b8c5` |
| Python: the five line shapes, both discrete sets, the pdf round trip, `256×4` D65 xy, prism Split and Terminate | 115 pytest, `mypy --strict` clean on 17 files, 163/163 stub definitions | all pass | `crates/taffeta-py/tests/test_hero.py` (4 tests) | `092b8c5` |

#### Benchmarks

All three tables are from `docs/hero-wavelengths-report.md` (§3, §4 and §5). The
benches are `#[ignore]`d and were run in release with `--test-threads=1`; the D65
table averages 64 seeds and the variance tables 32, and the FoM is
`(Var_ref · t_ref) / (Var_method · t_method)` at equal wall-clock time.

The fair six-way D65 comparison, exact white `xy = (0.312727, 0.329023)`, RMS `xy`
error at each sample count:

| Samples `N` | `Sobol` Hero4+Prod | `Sobol` Single1+Prod | `Sobol` Single1+Unif | `Pseudo` Hero4+Prod | `Pseudo` Single1+Prod | `Pseudo` Single1+Unif |
|---:|---:|---:|---:|---:|---:|---:|
| 64 | `5.44e-4` | `1.31e-3` | `4.56e-3` | `7.02e-3` | `4.58e-2` | `6.62e-2` |
| 256 | **`7.71e-5`** | `2.16e-4` | `4.43e-4` | `3.72e-3` | `2.33e-2` | `3.27e-2` |
| 1 024 | `1.63e-5` | **`1.84e-5`** | **`4.66e-5`** | `1.93e-3` | `1.24e-2` | `1.79e-2` |
| 4 096 | `2.45e-6` | `5.08e-6` | `1.20e-5` | `9.71e-4` | `5.62e-3` | `8.04e-3` |
| 16 384 | `1.99e-6` | `2.01e-6` | `2.09e-6` | `4.25e-4` | `2.68e-3` | `4.05e-3` |
| 65 536 | `1.97e-6` | `1.97e-6` | `1.98e-6` | `2.40e-4` | `1.33e-3` | `1.84e-3` |

Samples to reach `1e-4` RMS `xy`, which is the row the decision rests on:
`Sobol` Hero4+Prod `256`, Single1+Prod `~512` (`~2×`), Single1+Unif `~700–1 024`
(`~3–4×`); all three Sobol curves hit the `1.97e-6` discretisation floor of the
D65 table at `16 384`. Under pseudo-random, extrapolated by `1/√N` from the
65 536 row: Hero4+Prod `~3.8e5` bundles, Single1+Prod `~1.16e7` rays (`~31×`) and
Single1+Unif `~2.23e7` (`~59×`, of which `~1.9×` is the product density and
`~31×` the four-wavelength rotation).

Equal-time per-cell ΔE00, true CIEDE2000 between each estimate cell and its
reference cell (`XyzMap::delta_e2000_against`), both converted against the
reference map's mean white:

| Fixture | Method | `N` | Time/run | RMS `ΔE00` | FoM vs `Single1+Src` | FoM vs `Single1+Prod` |
|---|---|---:|---:|---:|---:|---:|
| Non-dispersive coated cascade (`0.00` terms/ray) | `Hero4 + Prod (Split)` | 1 024 | 8.07 ms | **1.029** | **`9.32×`** | **`6.71×`** |
| | `Single1 + Prod` | 3 120 | 7.37 ms | 2.790 | `1.39×` | `1.00×` |
| | `Single1 + Src` | 3 120 | 6.62 ms | 3.468 | `1.00×` | — |
| Dispersive N-BK7 cascade (`4.00` terms/ray at exit) | `Hero4 + Prod (Split)` | 1 024 | 8.81 ms | **1.039** | **`8.12×`** | **`5.57×`** |
| | `Hero4 + Prod (Terminate)` | 1 024 | 6.59 ms | 6.147 | `0.31×` | `0.21×` |
| | `Single1 + Prod` | 4 648 | 11.11 ms | 2.183 | `1.46×` | `1.00×` |
| | `Single1 + Src` | 4 648 | 9.99 ms | 2.779 | `1.00×` | — |
| Dispersive-entry N-SF11 prism (`1.00` terms/ray at entry) | `Hero4 + Prod (Split)` | 1 024 | 1.96 ms | **5.333** | **`3.77×`** | **`3.75×`** |
| | `Hero4 + Prod (Terminate)` | 1 024 | 1.39 ms | 15.082 | `0.66×` | `0.66×` |
| | `Single1 + Prod` | 1 024 | 0.93 ms | 14.959 | `1.01×` | `1.00×` |
| | `Single1 + Src` | 1 024 | 0.81 ms | 16.055 | `1.00×` | — |

Off-path A/B against `main` `7b8e987`, interleaved release runs of two compiled
harnesses, on the default monochromatic loops (`trace.rs` 0 lines changed):

| Workload (default monochromatic path) | Pairs | `main` median `[min..max]` | `092b8c5` median `[min..max]` | Delta |
|---|---:|---|---|---|
| H2 40-facet det. scalar (25 rays, `1e-6`) | 5 | `5.77 ms` `[5.68..6.13]` | `5.66 ms` `[5.50..5.78]` | `−1.91 %` |
| H2 40-facet det. polarized (25 rays, `1e-6`) | 5 | `10.84 ms` `[10.59..11.26]` | `10.68 ms` `[10.64..11.19]` | `−1.48 %` |
| H2 40-facet roulette scalar (2 048 rays) | 5 | `24.29 ms` `[24.17..25.20]` | `24.13 ms` `[23.98..24.54]` | `−0.66 %` |
| H2 40-facet roulette polarized (2 048 rays) | 5 | `30.77 ms` `[30.47..31.40]` | `30.89 ms` `[30.52..31.04]` | `+0.39 %` |
| Expansion plate det. scalar (32 threads) | 15 | `43.00 ms` `[40.40..51.70]` | `44.90 ms` `[42.10..53.90]` | `+4.42 %` (28 % multi-thread jitter) |
| Expansion plate det. polarized (32 threads) | 15 | `66.80 ms` `[63.70..79.60]` | `71.90 ms` `[65.00..78.90]` | `+7.63 %` (25 % multi-thread jitter) |
| Expansion plate det. scalar (`RAYON_NUM_THREADS=1`) | 15 | `297.00 ms` `[293.70..309.60]` | `302.40 ms` `[299.00..318.60]` | `+1.82 %` (overlapping) |
| Expansion plate det. polarized (`RAYON_NUM_THREADS=1`) | 15 | `446.70 ms` `[438.10..462.70]` | `442.00 ms` `[435.80..451.30]` | `−1.05 %` (faster) |

The 15-pair single-threaded rows are the measurement: the `+4.42 %` and `+7.63 %`
on a 43 ms test are rayon scheduling, and §7 item 26 keeps both readings.

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| Hero against a pseudo-random uniform baseline | the first claim was ">256× fewer samples than uniform" | the QMC factor was folded into the sampler's gain | the six-way table stands in its place: `3–4×` against Sobol uniform and `~2×` against single-λ with the product density, `~59×` against pseudo-random | report §3; §7 item 23 |
| `delta_e00_rms` as `\|ΔE00(est, white) − ΔE00(ref, white)\|` | not a colour error; it read `13.17×` | a variance claim on the wrong functional | per-cell `XyzMap::delta_e2000_against`, `9.32×` | report §6; §7 item 24 |
| Leaving the dispersive case unmeasured | `Terminate` looked acceptable on the non-dispersive cascade | it reads `0.31×` and `0.66×` FoM for colour | `Split` is the colour default; `Terminate` is for flux only | report §4; §7 item 25 |
| A 0.1 nm product grid with no source knots | a `0.05 nm` laser line resolved on the grid's spacing, not the line's | a laser source would be mis-coloured | the source's knots merged in, with zero-guard knots around disjoint lines | report §6 |
| `HeroDetectorHit::inv_pdf` offered as a weight | invites multiplying `1/p` a second time | a silent double count on every companion | documented diagnostic-only; `weights` already carry `S / (N p)` | report §1 |
| `TerminateSecondary` at the branch choice (pbrt's placement) | the companions die on the branch, including a reflection | a waveguide would lose them at the first bounce | branch-aware, only a dispersive refraction or a grating order separates | report §1 |
| Mitsuba's rounded span constants in the inverse CDF | endpoint error at `λ = 830 nm` | — | exact `f64` `tanh(1.2816)` / `tanh(2.1024)`, cancellation-free convex combination | report §6 |
| The 32-thread expansion-plate A/B as a regression | `+4.4 %` scalar and `+7.6 %` polarized, on a 43 ms test with 25–28 % jitter | a false regression, or a false win | 15 single-thread pairs: `+1.82 %` / `−1.05 %`, overlapping | report §5; §7 item 26 |
| Hero bundle widths 2, 4, 8 | common 16,384-bundle D65 run | RMS xy `9.975e-5 / 7.707e-5 / 3.928e-5` | Median trace times `6.224 / 6.491 / 48.057 ms` on the shared machine | [C1 coverage report](c1-coverage-report.md) |

### 5.19 Colour per eyebox cell

Fixture set: the graded TiO2 partial-mirror cascade on a `16 × 4` eyebox grid, the
coated diffractive expansion plate on `12 × 4`, the coated/uncoated step at
`x = 0` on both a `16 × 4` grid (edge on a cell wall) and a `15 × 4` grid (edge
mid-cell), and a Python half-aperture. Every stochastic row is Sobol hero
sampling at `2 048 × 4` averaged over 16 seeds; the references are deterministic
`M1` at 200 `EqualPower` wavelengths for the cascade and 100 for the plate, and a
closed-form integral for the step.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Achromatic lossless D65: `ΔE00` and `Δu′v′` | `≤0.1` and `≤1e-4` everywhere; CCT `6504 ± 50 K` valid, 532 nm flagged invalid | 0.1 and 1e-4 | `crates/taffeta-waveguide/tests/colour_eyebox.rs::achromatic_lossless_d65_has_delta_e00_under_0_1_and_duv_under_1e_4` | `5980505` |
| TiO2 cascade hero xy against a 200-λ `EqualPower` M1 sum, per cell | every lit cell within `3σ` | 3σ | `…::tio2_cascade_hero_xy_agrees_with_deterministic_per_lambda_sum_within_3_sigma` | `5980505` |
| Photometric units, collimated D65 | `<1e-6` relative on M1 (`2.5 W` over `100 mm²`), `<1e-5` on hero `16 384×4`; cd/m² `<1e-6` | 1e-6 and 1e-5 | `…::photometric_units_collimated_d65_matches_analytic_lux_to_1e_6` | `5980505` |
| Jackknife SE against the analytical multivariate delta method, u′ and v′ | `<5 %` relative on every lit cascade cell (`B = 20`) | 5 % | `…::jackknife_uv_se_matches_multivariate_delta_method` | `5980505` |
| 95 % CI coverage against a 10⁷-ray reference (400 trials × 8 cells, `B = 16`) | X `93.41 %`, Y `93.50 %`, Z `93.41 %`, u′ `93.75 %`, v′ `94.78 %`, ΔE00 `94.56 %`; with the seeds since 0.2.1 `95.78`, `95.47`, `95.56`, `95.59`, `93.81` and `94.53 %` | 93–97 % | `…::bench_ci_coverage_95_against_1e7_reference` (`#[ignore]`d) | `5980505` |
| Shared-bandwidth KDE at a pure luminance edge | `Δu′v′ ≤ 1e-3` for `KDE-Abramson` and `KDE-kNN` on a hard half-aperture D65 edge | 1e-3 | `…::kde_colour_no_false_chroma_at_pure_luminance_edge` | `5980505` |
| Determinism and closure, `Nearest` / `CIC` / `Abramson` / `k-NN` | bit-identical at 1, 4 and 8 threads; XYZ and energy closure `<1e-12` relative | 1e-12 | `…::colour_map_determinism_1_4_8_threads_and_energy_xyz_closure` | `5980505` |
| Python: `ColourMap`, `colour_map_from_hero_batches`, `ColourWhite`, `PhotometricCalibration`, `ColourSummary` | 118/118 pytest, `mypy --strict` clean on 18 files, 171/171 stub definitions | all pass | `crates/taffeta-py/tests/test_colour_eyebox.py` (2 tests) | `5980505` |

#### Benchmarks

All three tables are from `docs/colour-eyebox-report.md` §3. One `#[ignore]`d
bench, release, `--test-threads=1`:
`cargo test --release -p taffeta-waveguide --test colour_eyebox bench_equal_time -- --ignored --nocapture --test-threads=1`.

TiO2 graded partial-mirror cascade, `16 × 4`, reference 200-λ M1:

| Method | Budget | Time / run | Per-cell `ΔE00` RMS | Notes |
|---|---:|---:|---:|---|
| `M1 (BeamTracer)` | 16 `EqualPower` λ | **0.61 ms** | 0.4294 | quadrature error against the 200-λ reference |
| `M1 (BeamTracer)` | 64 `EqualPower` λ | **1.68 ms** | **0.0123** | ~10× faster and 31× lower error than Binned Nearest |
| `Binned (CloudInCell)` | 2 048 × 4 Sobol | 16.17 ms | **0.1400** | 2.76× below Nearest; mirror edges sit inside cells, away from the CIC leakage |
| `Binned (Nearest)` | 2 048 × 4 Sobol | 16.39 ms | 0.3866 | no spatial bias, more cell-scale variance |
| `KDE (Abramson)` | 2 048 × 4 Sobol | 17.18 ms | 2.1841 | blurs the mirror apertures into the dark gaps |
| `KDE (k-NN)` | 2 048 × 4 Sobol | 17.87 ms | 2.0526 | the same aperture blur |

Coated diffractive expansion plate, `12 × 4`, reference 100-λ M1. `BeamTracer`
evaluates the same `GuidedGrating` equation and efficiency table as the ray
tracer — checked at `65 536 × 4` Sobol rays, `rel_Y_diff = 3.30e-3` and per-cell
`ΔE00 RMS = 0.93` — so there is no grating-model mismatch; the `7.90 %` raw
radiant-energy difference is the UV `< 360 nm` tail of D65, where
`HeroDensity::Color` puts no probability and `ȳ = 0`.

| Method | Budget | Time / run | Per-cell `ΔE00` RMS | Notes |
|---|---:|---:|---:|---|
| `M1 (BeamTracer)` | 16 `EqualPower` λ | 2.33 ms | 13.0575 | too few discrete λ for a dispersive grating |
| `M1 (BeamTracer)` | 64 `EqualPower` λ | **6.82 ms** | **1.4214** | ~9× faster and lowest error once λ is resolved |
| `KDE (Abramson)` | 2 048 × 4 Sobol | 73.23 ms | **1.8245** | best stochastic estimator, 2.67× below Nearest |
| `KDE (k-NN)` | 2 048 × 4 Sobol | 82.11 ms | 1.9494 | smooths the continuous dispersive gradient |
| `Binned (CloudInCell)` | 2 048 × 4 Sobol | 65.26 ms | 2.0489 | 2.38× below Nearest |
| `Binned (Nearest)` | 2 048 × 4 Sobol | 64.95 ms | 4.8684 | the noisiest |

Bias at a sharp colour edge, coated against uncoated at `x = 0`, all four
estimators on the same `65 536 × 4` Sobol rays, the reference the closed-form
integral and not a second estimator:

| Alignment | Method | All-cell `ΔE00` RMS | Edge-cell RMS | Edge-cell max | Straddle cell RMS |
|---|---|---:|---:|---:|---:|
| Edge on a cell wall (`16 × 4`) | `Binned (Nearest)` | **0.0054** | **0.0058** | **0.0087** | — |
| | `Binned (CloudInCell)` | 0.7428 | 2.0991 | 2.5632 | — |
| | `KDE (Abramson)` | 1.6940 | 4.7186 | 5.4887 | — |
| | `KDE (k-NN)` | 1.8135 | 4.9974 | 5.9069 | — |
| Edge mid-cell (`15 × 4`) | `Binned (Nearest)` | 0.1061 | 0.0628 | 0.1103 | 0.0788 |
| | `Binned (CloudInCell)` | **0.0324** | **0.0237** | **0.0394** | **0.0264** |
| | `KDE (Abramson)` | 0.7304 | 1.5838 | 2.3379 | 0.1948 |
| | `KDE (k-NN)` | 0.8836 | 1.9593 | 2.9225 | 0.0202 |

The 16-column Nearest row is the one to distrust: `0.0054` is flattered by Sobol
points aligning with power-of-two cells, and `0.1061` on 15 columns is the
realistic figure. Both are kept, because the pair is what shows that CIC's error
is alignment-dependent and Nearest's is not.

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| A reference of `Binned (Nearest)` on the same rays | `0.0000` by construction, and a table that agreed with itself | a zero error that means nothing | closed-form reference, both alignments | report §4; §7 item 27 |
| The 16-column alignment as the headline row | Sobol points align with power-of-two cells | Nearest's error understated by `20×` | both tables kept; `0.1061` on 15 columns is quoted | commit `5980505`; §7 item 27 |
| Benchmark pupil axes `half_x 1.5 / half_y 0.4` with `dir = +x, up = +y` | `axis_u = dir × up = +z`, so `±1.5 mm` lay across the `2.0 mm` slab and the cascade read a `55.6` ΔE00 mismatch against `BeamLaunch` | a benchmark measuring its own geometry error | `0.4 / 1.5`: `0.1400` CIC and `0.0123` M1 | report §4 |
| One bandwidth per channel | would smooth X, Y and Z differently | chroma invented at a luminance edge | one shared set derived from `X + Y + Z`; the test pins `Δu′v′ ≤ 1e-3` | report §1 |
| Point estimates as the mean of per-batch estimates | biased on u′v′ and ΔE00, which are nonlinear | a finite-sample Jensen bias in every reported colour | estimate on the pooled mean map; the batches give only the spreads | report §1 |
| The analytical delta method for the nonlinear cells and the twelve summaries | one CIEDE2000 derivative per cell and one derivation per summary metric | — | leave-one-batch-out jackknife, within `5 %` of the delta method on u′ and v′ | report §5 |
| 512 rays per batch on the Python half-aperture | Gaussian tails reach the dark half at `Y ~ 1e-5` carrying single-ray spectral noise (`Δu′v′ = 0.0029`) while the edge cells stay `<1e-3` | a dark-region artefact read as a colour error | more rays per batch; the edge assertion is what the test pins | report §4 |
| A shared-bandwidth KDE on a sharp colour edge | `1.58–4.72` ΔE00 RMS of smoothing bias | a step becomes a ramp | route a step to `Nearest` (wall) or `CloudInCell` (mid-cell), or to M1 | §4.17; §6 |
| Photopic `V(λ)` as an observer-independent luminance | exact only for `Cie1931_2deg`, where `ȳ ≡ V` | a lux figure that moves with the observer | documented; other observers' luminance channel is what `Y` is | report §6 |

### 5.20 M1c: trace once, re-weight scalar, polarized and spectral

Fixture set: the 40-facet array (`40 × 4` eyebox, used for every timing),
the 8-facet array, the 40-mirror cascade, the partial-mirror cascade (whose slab
faces are `IdealCoating::splitter(0.0)`, the `R = 0` case the topology check is
about), the mirrored pentaprism and the roof pentaprism. Report:
[`docs/m1c-reweighting-report.md`](m1c-reweighting-report.md).

The estimator splits a design search in two: trace the beam tree once with a
signature-preserving merge policy, then evaluate any per-region coating design
without retracing. `ScalarReweightTable` evaluates scalar monomials;
`PolarizedReweightTable` walks a pruned prefix trie of 2×2 Jones matrices and
applies it to the source coherency matrix; `SpectralPolarizedReweightTable` adds
wavelengths. Every evaluation reports `culled_power_bound`, an upper bound on the
power the cutoff, depth or interaction limit removed.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Scalar re-weighting against a full retrace, 40-mirror cascade and 8-facet array | `< 1e-12` relative on the delivered map and on every cell | 1e-12 | `crates/taffeta-waveguide/tests/beam_reweight.rs::scalar_reweight_matches_full_retrace_to_1e_12_on_cascade_and_facets` | `a754dce` |
| Polarized re-weighting against a full polarized M1 retrace, 8-facet array and 40-mirror cascade x 3 coating designs x six inputs (`s`, `p`, ±45°, both circulars, unpolarized) plus partially polarized | `< 1e-12` per Stokes component on all 36 scene x design x state pairs; the 4×4 Mueller path and the uncached walk also `< 1e-12` | 1e-12 | `…/beam_reweight.rs::polarized_reweight_matches_full_retrace_to_1e_12_on_facet_array_and_cascade` | `a754dce` |
| Exactness on the **40-facet array**, 6 inputs x 3 designs, at cutoff 0 with `max_depth = 14` | `< 1e-12` on every cell across all 18 design x state pairs, and the bound covers the full-depth (`1e-6`) difference on all 18 | 1e-12 | `…/beam_reweight.rs::polarized_reweight_exactness_on_40_facet_array_all_six_states_and_three_designs` | `a754dce` |
| `culled_power_bound` covers the cutoff-0 difference, 40-facet array, at `1e-4` and `1e-6` | holds on the base, the steep-ramp and the ghost-amplifying 65 nm uniform design at both cutoffs | `culled_power_bound ≥ \|reweight − retrace(0)\|` | `…/beam_reweight.rs::culled_tail_bound_covers_retrace_difference_on_40_facet_array` | `a754dce` |
| Spectral re-weighting against an independent `trace_spectral_xyz`, non-dispersive single trace and dispersive N-BK7 per-λ | `< 1e-11` relative XYZ; `traced_per_wavelength` reads `false` for the non-dispersive scene and `true` for the dispersive one | 1e-11 | `…/beam_reweight.rs::spectral_reweight_non_dispersive_and_dispersive_and_thread_determinism` | `a754dce` |
| Determinism across thread counts | `to_bits()` equality at 1, 4 and 8 threads | exact | same test | `a754dce` |
| Validity refusals: a geometry, index or interaction-kind change; a detector coating; an out-of-range surface; a TIR turned into a transmission; reflection added on a `R = 0` slab face (polarized **and** scalar); an untraced diffraction order; a design aimed at an uncoated ideal mirror | every case returns a named `Err` | — | `…/beam_reweight.rs::validity_checks_refuse_geometry_changes_and_tir_to_transmission`, `…::a_coating_design_cannot_target_a_pentaprisms_mirror_faces` | `a754dce`, `707f6e6` |
| Coordinate search over per-facet SiO₂ thicknesses, s-polarized, confirmed by a full retrace | `2.48×` uniformity (`0.0983 → 0.2439`) in `15.47 ms` over 101 evaluations; the delivered difference from the retrace `7.60e-6`, inside the bound the run reported | — | `…/beam_reweight.rs::coordinate_search_improves_polarized_eyebox_uniformity_and_matches_retrace`, `crates/taffeta-py/examples/reweight_optimize.py` | `a754dce` |
| A pentaprism's mirror faces keep their own weight under a design that varies only the entrance and exit coatings | `3.5e-16` (mirrored pentaprism) and `1.0e-15` (roof pentaprism) against a full polarized retrace, five input states each | 1e-12 | `…/beam_reweight.rs::a_pentaprisms_mirror_faces_keep_their_weight_under_a_coating_design` | `707f6e6` |
| The wheel's counts | 122 pytest and 184/184 stub names at the M1c branch; 129 pytest and 188/188 names at `2bd2ae7` | all pass, `mypy --strict` clean | `crates/taffeta-py/tests/test_reweight.py`, `render_api_reference.py` | `a754dce`, `2bd2ae7` |

Note (2026-12-20): the scalar table is now incidence-aware (§5.27), keyed on
cosine and side per query, with conflicting delivered queries refused by name
and `FACET_SCALAR_DEPTH = 14`. The interim depth-11 truncation and its
resolution are in §5.26 and §5.27; the M1c timings above are unchanged.

#### Benchmarks

Measured in release with
`cargo test --release -p taffeta-waveguide --test beam_reweight m1c_speed_and_ablation_benchmarks -- --ignored --nocapture --test-threads=1`,
**15 independent runs per row** after warmup, quoting **median `[min..max]`**. The
40-facet array with a `40 × 4` eyebox; the quoted target is `< 1 ms` scalar and
`< 10 ms` polarized.

| Mode / workload | Trace-once build | Evaluation time, median `[min..max]` | Structure counts | Note |
|---|---|---|---|---|
| Scalar monomial, `1e-4` | `29.39 ms` | **`0.0051 ms`** `[0.0050..0.0054]` | 127 beams → 33 monomials, 62 events | `196×` under the `< 1 ms` target |
| Polarized Jones, `1e-4`, reusable workspace | `29.43 ms` | **`0.0858 ms`** `[0.0853..0.0865]` | 8 886 trie nodes, 127 leaves, 3 755 cut leaves, 172 coating queries | `116×` under the `< 10 ms` target |
| Polarized unpolarized input, `1e-4`, `0.5 · J J†` | `29.43 ms` | **`0.0827 ms`** `[0.0824..0.0838]` | same | the fast coherency path |
| Polarized 4×4 Mueller, `1e-4`, unpolarized | `29.43 ms` | `0.2513 ms` `[0.2492..0.2550]` | same | `3.04×` slower than 2×2 coherency |
| Polarized without the prefix cache, `1e-4` | `29.43 ms` | `1.2427 ms` `[1.2359..1.2850]` | same leaves and cut leaves walked unshared | the cache is `14.48×` faster |
| Polarized Jones, `1e-6`, reusable workspace | `222.34 ms` | **`0.4691 ms`** `[0.4618..0.4816]` | 54 098 trie nodes, 324 leaves, 21 262 cut leaves, 331 queries | `21×` under the `< 10 ms` target |
| Polarized unpolarized input, `1e-6` | `222.34 ms` | **`0.4563 ms`** `[0.4492..0.4622]` | same | the fast coherency path |
| Polarized 4×4 Mueller, `1e-6`, unpolarized | `222.34 ms` | `1.4538 ms` `[1.4365..1.5005]` | same | `3.19×` slower than 2×2 coherency |
| Polarized without the prefix cache, `1e-6` | `222.34 ms` | `7.3843 ms` `[7.3461..7.4573]` | same | the cache is `15.74×` faster |
| Spectral polarized, 16 `EqualPower` λ, `1e-4` | `29.43 ms` (once) | **`0.3600 ms`** `[0.3281..0.4340]` | non-dispersive single trace, rayon over λ | full XYZ, `ColourMap` and chroma-only ΔE00 |
| Spectral polarized, 64 `EqualPower` λ, `1e-4` | `29.43 ms` (once) | **`0.7097 ms`** `[0.6446..0.7537]` | same | `0.71 ms` for all 64 wavelengths |

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| 4×4 Mueller transport instead of 2×2 coherency | `0.2513` and `1.4538 ms` against `0.0858` and `0.4691 ms` | `3.04–3.19×` slower, bit-identical Stokes | rejected | `report §3` |
| An uncached per-leaf path walk instead of the prefix cache | `1.2427` and `7.3843 ms` | the cache is `14.48×` / `15.74×` faster, and the first version lost to it (`0.0618` against `0.0517 ms`) until the allocation was removed | rejected | `report §3`, §4 |
| Monomials only, polarized left out (the plan's original scope) | overruled by the owner before review: every real waveguide projector is polarized | the scalar table cannot carry a Jones phase, so the polarized trie is what the estimator is | scope changed in `docs/plan-2026-12.md` §"M1c" | plan §"M1c" |
| Re-weighting a default `Auto` merge result | a merged arrangement has no per-piece `PathSignature` | the table needs `Signature` (the default in `trace_scalar_reweight`), `Auto { preserve_signature: true }` or `None` | refused by construction, documented | M1b follow-up, `af2044c`; plan §"M1b" |
| Cold-cache `NavetteCoating` on a brand-new stack | `~1–2 µs` per unique query, `~0.3 ms` for 172 queries | still far below the `< 10 ms` target; a `CoatingLut` removes the TMM solves entirely | accepted with the note | `report §6` |
| A tight bound when `max_depth` cuts the guided beam | `0.90` at a cut where `7.6e-6` is delivered to the eyebox | the bound is conservative by construction, not wrong; a `max_depth` that lets the guided beam exit keeps it tight | accepted, documented, §5.29 | `report §6` |
| The first version's speeds | `0.0037 ms` scalar; `0.0618` and `0.1322 ms` polarized; `0.54` and `1.11 ms` spectral at 16 and 64 λ | superseded by `0.0051`; `0.0858` and `0.4691`; `0.3600` and `0.7097` — the cut leaves cost the polarized rows, the reusable workspace saved the spectral ones | the landed numbers are these, and §7 item 29 keeps the pair | [`2026-12-14_m1c-trace-once-re-weight-scalar-and-polarized_d1fcf1.md`](results-data/worker-reports/2026-12-14_m1c-trace-once-re-weight-scalar-and-polarized_d1fcf1.md) |

### 5.21 Roof prisms and the pentaprism

`PrismSection::pentaprism` with `Pentaprism`, the general convex solid
(`solid.rs`: `Polyhedron`, `PolyhedronBuilder`, `HalfSpace`, `from_half_spaces`),
and `roof.rs` (`RoofPrismBuilder::roof`, `amici_roof`, `roof_pentaprism`). Tests
are in `crates/taffeta-waveguide/tests/{pentaprism,roof_prism,roof_polarization}.rs`,
the oracle they are checked against is `tests/support/{oracle,planes}.rs`, and the
wheel's are in `crates/taffeta-py/tests/test_roof_pentaprism.py`. Every threshold
below is `1e-12` unless the row says otherwise. Report:
[`docs/roof-pentaprism-report.md`](roof-pentaprism-report.md).

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Pentaprism section: five faces, the five angles, area and perimeter that close | exact | 1e-12 | `…/pentaprism.rs::the_section_is_the_five_angled_pentagon_it_claims_to_be` | `2bd2ae7` |
| Pentaprism roles are the five distinct faces the section orders | exact | exact | `…/pentaprism.rs::the_roles_are_the_faces_the_section_orders_them_in` | `2bd2ae7` |
| Pentaprism deviation is `R(90°)` about the mirror-line, 24 directions in and out of the section | `≤ 2.9e-16` | 1e-12 | `…/pentaprism.rs::the_deviation_is_a_quarter_turn_for_every_direction_in_the_cone` | `2bd2ae7` |
| Pentaprism direction map is a proper rotation (`det = +1`, `MᵀM = I`) | `≤ 4.4e-16` | 1e-12 | `…/pentaprism.rs::the_direction_map_is_a_proper_rotation` | `2bd2ae7` |
| A polished pentaprism leaks at its reflectors, by the closed-form Fresnel at 22.5° | matches | closed form | `…/pentaprism.rs::a_polished_pentaprism_leaks_the_beam_at_its_reflectors` | `2bd2ae7` |
| Pentaprism ledger closes, mirrored reflectors cost nothing | `≤ 1.1e-16` | 1e-12 | `…/pentaprism.rs::the_energy_ledger_closes_for_a_mirrored_pentaprism` | `2bd2ae7` |
| A `Mirror` wall is an ideal reflector | exact | 1e-12 | `…/pentaprism.rs::a_mirror_wall_is_an_ideal_reflector` | `2bd2ae7` |
| Amici: 90° deviation by two TIRs at 60°, 18.8° inside the critical angle | `≤ 1.8e-15` | 1e-12 against the oracle and the half turn | `…/roof_prism.rs::an_amici_roof_prism_turns_the_beam_ninety_degrees_by_two_tir` | `2bd2ae7` |
| Roof erects the image where the plain prism inverts it (`det +1` against `−1`), full 3×3 map against the oracle | `≤ 6.7e-16` | 1e-12 | `…/roof_prism.rs::the_roof_erects_the_image_where_the_plain_prism_inverts_it`, `…::the_plain_right_angle_prism_has_determinant_minus_one` | `2bd2ae7` |
| Ridge-angle error `ε`: the two orders part by `n·√2·sin(2ε)`, across the section, along `z` | ratio `1.000000065` (1′), `0.999999999` (10″), `1.000000016` (30″); `≤ 6.5e-8` relative | `1e-6` relative to the closed form | `…/roof_prism.rs::a_ridge_angle_error_separates_the_two_orders_into_two_beams` | `2bd2ae7` |
| Watertight: every edge on exactly two faces, `V − E + F = 2`, per-solid corner counts | exact | `1e-9` mm shared corners | `…/roof_prism.rs::the_solids_are_watertight_and_euler_closes` | `2bd2ae7` |
| Volume by the divergence theorem against the closed form | `≤ 3.3e-16` relative | 1e-12 relative | `…/roof_prism.rs::the_amici_volume_by_the_divergence_theorem_is_the_closed_form` | `2bd2ae7` |
| `10⁵` rays from random interior points each meet exactly one face | exactly 1 | exactly 1 | `…/roof_prism.rs::a_hundred_thousand_rays_from_inside_each_meet_exactly_one_face` | `2bd2ae7` |
| Ledger closes for both roofed solids | `≤ 1.1e-16` | 1e-12 | `…/roof_prism.rs::the_energy_ledger_closes_for_both_roof_prisms` | `2bd2ae7` |
| One roof face is the Fresnel retarder at 60°: unit modulus, 139° of phase | `≤ 1.1e-16` | 1e-12 against `r_s`, `r_p` | `…/roof_polarization.rs::a_roof_face_is_the_fresnel_retarder_it_is_made_of` | `2bd2ae7` |
| The Amici's exit field equals the 3-D Jones oracle's, five states x both roof orders | `≤ 1.2e-15` per component | 1e-12 | `…/roof_polarization.rs::the_amici_roof_is_the_four_face_jones_chain_the_oracle_walks` | `2bd2ae7` |
| The output Stokes vector, in the exit face's own pair, matches the oracle's | `≤ 8.9e-16` per parameter | 1e-12 | same test | `2bd2ae7` |
| The composite retardance is the oracle's, and it is a retarder: `72.761227°` | `0` | 1e-12 | same test | `2bd2ae7` |
| The roof pentaprism's roof pair carries the same 3-D chain | `≤ 1.4e-15` per component and per Stokes parameter | 1e-12 | `…/roof_polarization.rs::the_roof_pentaprisms_roof_pair_is_the_same_jones_chain` | `2bd2ae7` |
| Roofed chain: no loss in either channel, no diattenuation, `T⁴` out | exact | 1e-12 | `…/roof_polarization.rs::the_amici_roof_is_two_roof_reflections_and_two_windows` | `2bd2ae7` |
| An uncoated roof leaves a linear image elliptical, `S₃/S₀ = 0.352472110744` | the oracle's exact value | exact | `…/roof_polarization.rs::an_uncoated_roof_leaves_the_image_elliptical` | `2bd2ae7` |
| A TIR's reported field is the reflected one, transverse and `r_s`, `r_p` times the input | `≤ 1e-16` | 1e-12 | `…/polarized.rs::a_total_internal_reflection_reports_the_reflected_field` | `2bd2ae7` |
| Roof pentaprism: full 3×3 direction map out of the section, both roof orders, `det = −1`, equal to `R(90°)·S` | `≤ 3.7e-14` (`det` to `4e-14`, `MᵀM` to `6.8e-14`) | 1e-12 | `…/roof_prism.rs::the_roof_pentaprism_keeps_a_quarter_turn_and_three_reflections` | `2bd2ae7` |
| An ideal reflector between two **different** media is an ideal reflector | `≤ 1e-16` | 1e-12 | `crates/taffeta-core/src/polarization/transfer.rs::tests::an_ideal_mirror_between_two_media_is_an_ideal_mirror` | `42c5261` |
| Wheel: deviation, roles, watertightness, ledger through the binding | as above | as above | `crates/taffeta-py/tests/test_roof_pentaprism.py` (7 tests) | `2bd2ae7` |
| Stubs, `mypy --strict`, API reference | `188/188` names, 0 errors | — | `render_api_reference.py`, `mypy --strict` | `2bd2ae7` |

#### Benchmarks

C1 measured three release runs of 4096 rays on the shared machine. Amici
medians were 5.058 ms scalar and 7.311 ms polarized. Roof pentaprism medians
were 5.212 ms scalar and 7.611 ms polarized. See the [C1 coverage report](c1-coverage-report.md).
A quiet repeat on 2026-12-24 (`e04dbd42`, three runs) gave 4.754 ms and 6.885 ms
for the Amici and 5.000 ms and 6.988 ms for the pentaprism.

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| The textbook `6nε` ridge formula, pinned to `√2/3` | the reconciliation did not hold: `4√2 ≈ 5.657` against `6` | the comparison was dropped; `n·√2·sin(2ε)` is derived from the dihedral and the trace follows it to `6.5e-8` relative | rejected | `report §2` |
| Loss and DOP as the roof's polarization check | a field with the wrong phase passes it | the 3-D field oracle replaced it, `1.2e-15` per component | rejected | `report §2`, §4 |
| Three nearly parallel probes for the direction map | within 1.1° of the axis, the map failed orthonormality for conditioning reasons | rebuilt on centred differences exact for a linear map | rejected | `report §3` |
| 60° of incidence asserted per trial | with a 1° acceptance cone the incidence sweeps 58.3–61.7° | the exact 60° is asserted from the face's direction (`cos 60° = cos 45°·cos 45°`), and the per-ray assertion is the TIR margin | rejected as a false gate | `report §3` |
| The roof pentaprism's roof pair mirrored | 49.21° is 8° inside the critical angle, so TIR is lossless; the code mirrored only the flat reflector | the doc comment and the fixture were corrected to the code, and the mixed part is a stated limitation | the code kept | `report §3`, §4 |
| `det = −1` measured only on in-section directions | `diag(1, 1, −1)` is the identity there, so the flip was untested | the map is now measured out of plane for both orders | rejected | `report §3` |
| The TIR field treated as a bug | a state whose last resolved face is a TIR carries the reflected field by design; the earlier reading was of a ghost leaf | a test pins it (`≤ 1e-16`) and the doc comment says what "last resolved" means | not a bug, documented | `report §3` |
| Ridge-edge diffraction, concave solids, automatic P-coatings | the ridge is a line and a plane-facet solid does not diffract; `from_half_spaces` is an intersection; nothing binds a stack to a roof face | out of scope, stated | deferred: P1/P2/P4 in the plan | `report §4`; plan §"After the roof prisms" |
| An out-of-plane deviation of exactly 90° everywhere | the Amici's map is a half turn out of the section: `acos(2(k·ê)² − 1)` | the closed form is stated instead of "90° everywhere" | accepted as stated | `report §4` |

### 5.22 The viewer's spectral colour dashboard

A separate workspace (`viewer/`), and no engine number depends on it. The report
is [`viewer/taffeta-viewer/colour-report.md`](../viewer/taffeta-viewer/colour-report.md),
the colour preparation is UI-free in `viewer/taffeta-view/src/colour.rs` and its
tests are `viewer/taffeta-view/tests/colour.rs`. Commit `a272d66`, with the
review's fixes folded in.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Integrated D65 displays white | each channel `\|1 − rgb\| ≤ 1/255` | `1/255` | `viewer/taffeta-view/tests/colour.rs::integrated_d65_displays_white` | `a272d66` |
| A monochromatic out-of-gamut colour keeps its luminance and moves toward white on the same u′v′ line | Y preserved to `1e-5`; collinearity to `1e-5` | `1e-5` on both | `…/tests/colour.rs::monochromatic_gamut_mapping_preserves_y_and_moves_towards_white` | `a272d66` |
| The 380–780 nm legend samples the same display function at both ends, and the spectral locus closes | exact | exact | `…/tests/colour.rs::legend_and_locus_follow_the_visible_cmf_range` | `a272d66` |
| A running hero analysis can be cancelled, and a completed one reports cell and summary uncertainties | cancelled run returns `None`; completed run has `summary_uncertainty`, per-cell u′v′ SE and a positive chroma-ΔE00 SE | — | `…/tests/colour.rs::cascade_analysis_can_be_cancelled_and_reports_cell_and_summary_uncertainties` | `a272d66` |
| Every planar preset delivers lit cells in ray and beam modes, and M1 reports no Monte Carlo interval | 6 preset x estimator pairs, all with lit cells | — | `…/tests/colour.rs::planar_presets_deliver_colour_in_both_ray_and_beam_modes` | `a272d66` |
| Chroma-only ΔE00 is independent of lightness | two cells of the same chromaticity at different Y read `< 1e-9` chroma-only (value and SE) while the full ΔE00 there is `> 1` | `1e-9` on chroma-only, `> 1` on the full value | `viewer/taffeta-view/src/colour.rs::tests::chroma_delta_e_is_independent_of_lightness` | `a272d66` |

#### Benchmarks

Captured with the release build on Windows, the machine of §1 plus an RTX 3090,
from `viewer/taffeta-viewer/colour-report.md`. "Load to first map" starts before
preset construction and includes window and GPU initialization; the colour job
starts when the request is submitted and ends when the UI-free report is ready;
viewer render time is CPU time inside `Viewer::render` while the job runs.

| Preset and source | Load to first map | Colour job | Viewer render, mean / max | Animation-frame interval |
|---|---:|---:|---:|---:|
| Cascade, D65 | 869 ms | 55.5 ms | 0.17 / 0.29 ms, 2 samples | no complete interval |
| Cascade, RGB laser | 791 ms | 51.7 ms | 0.10 / 0.14 ms, 2 samples | no complete interval |
| Facets, D65 (initial verification) | 1 064 ms | 375.5 ms | 0.07 / 0.15 ms, 4 samples | 139.4 ms mean, 2 intervals |

The report's own caveat, kept: the short cascade jobs finished before a full
animation-frame interval could be observed, and the facets sample measures
startup cadence and is too small to characterize sustained frame pacing. The
`3.89` chroma-only maximum and the `0.004` Δu′v′ threshold on the 192 lit cells
are read off the D65 capture, not asserted by a test.

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| Full ΔE00 against one fixed white as the default | `48.7` maximum on a map whose Δu′v′ maximum is `0.0031`, because the cells span about 40× in Y | the map repeated the luminance map | replaced by matched-white chroma-only (`3.89`), full value kept as a toggle | `a272d66`; `report` §"Display and analysis" |
| The first capture's layout | overlapping spectrum ticks, dense heatmap labels, a cropped summary | — | compact formatter on both detector axes, full CIE horseshoe, a white-centred inset at equal u′ and v′ scales (±2 JND for D65, ±7 JND for the laser) | `report` §"Captures and measurements" |
| Keep `gpui-kit` 0.13 as the shell | `gpui-px`/`gpui-d3rs` 0.5.10 need upstream `gpui` 0.2; `gpui-kit` uses `gpui-pre` 0.3.16 | incompatible element and window types | moved to `gpui` 0.2.2 with `gpui-component` 0.5.1 by the owner's approval | `report` §"Dependencies" |
| A GPUI-disabled build of the published `gpui-px` | its chart modules import GPUI unconditionally | the build fails | not worked around; the viewer builds with stock GPUI | `report` §"Verification and limitations" |
| Invalidation requested outside a rendered view, and a viewport-only capture | the stock-GPUI capture failed | — | the shared native configuration with a window refresh callback, and `xcap` 0.10.1 for the whole window | same |
| Frame-cadence measurement | no complete interval on either cascade capture, 2 intervals on the facets | **a gap**: too few to characterize pacing | no claim made | `report` §"Captures and measurements" |

### 5.23 `obvhs` wide BVH behind `BroadPhase`, opt-in

Commit `602e3b1`; report [`docs/obvhs-broadphase-report.md`](obvhs-broadphase-report.md).
`obvhs` 0.4.0 (MIT OR Apache-2.0) is an optional dependency of
`taffeta-waveguide` behind the default-off cargo feature `obvhs`.
`ObvhsBroadPhase` (`src/cwbvh.rs`) is a `BroadPhase` over `obvhs`'s eight-wide
compressed BVH (CWBVH, PLOC/SAH build with reinsertion, `f32` boxes, SSE
traversal) built from the same `surface_bounds` boxes `Bvh` uses, with two
recipes: `with_min_surfaces` indexes every box and `with_span_split` also applies
the crate's rule for boxes that span the scene. `Bvh` stays the default; the
default build, search and public API are unchanged. `examples/obvhs_bench` is
the synthetic slab and 40-mirror cascade harness, and `tests/broad_phase.rs`
plus `tests/obvhs.rs` hold both recipes to the same bit-exact standard as `Bvh`.

Four guards keep the `f32` tree exact: boxes are grown by `2e-6` of the scene's
largest coordinate (about `0.6 µm` on a 300 mm slab, some sixteen times `f32`'s
resolution there); the ray is shifted back by `obvhs`'s `1e-4` floor; the walk
cut-off is loosened by `1e-5` relative and `1e-4` absolute; and non-finite
coordinates, a direction component in the band below `1e-6`, or a search more
than 10 m behind its origin falls back to `LinearScan`.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Hits, ties and ledgers against `LinearScan`, both recipes, every crate fixture, at `t_min` −5, 0, 1e-9 and 2 mm | same surface, same `t`, same hit, same ledger | bit for bit | `crates/taffeta-waveguide/tests/broad_phase.rs::the_wide_tree_answers_exactly_what_the_linear_scan_answers` | `602e3b1` |
| Trace ledger under the wide tree against the linear scan, every fixture | same ledger, detector hits, interactions, TIRs and depth | bit for bit | `…/broad_phase.rs::the_ledger_is_bitwise_the_same_under_the_wide_tree` | `602e3b1` |
| A tie at the same `t` keeps the lower surface id | lowest id | exact | `…/broad_phase.rs::the_wide_tree_keeps_a_tie_for_the_lower_surface_id` | `602e3b1` |
| A direction component in the band `obvhs` refuses is answered by the scan | same surface and `t` | exact | `…/broad_phase.rs::the_wide_tree_leaves_a_hairline_direction_to_the_scan` | `602e3b1` |
| Generated 250-facet slab: every ray's hit and candidate list | scanned hit is offered by the wide tree | exact | `crates/taffeta-waveguide/tests/obvhs.rs::the_wide_tree_answers_a_generated_slab_exactly`, `…::the_wide_tree_never_leaves_a_hit_out_of_its_candidates`, `…::the_ledger_of_a_generated_slab_is_bitwise_the_same` | `602e3b1` |
| Ignored soak, 2 500-facet slab | same hit, tie and ledger | exact | `…/obvhs.rs::the_wide_tree_answers_a_large_generated_slab_exactly` | `602e3b1` |

#### Benchmarks

Two full runs on an idle AMD Ryzen 9 5950X (16 cores / 32 threads), 32 GB,
Windows 11, `rustc 1.100.0`, release, default `target-cpu`, 32 rayon threads;
the second run is quoted (the two agreed within `0.08×`, worst `1.27` against
`1.35` on slab 10 000). Protocol: deterministic config, fixed seed, one ray count
per scene (2048 down to 192), 7 repetitions per cell, median, four searches
interleaved and rotated; a trace was counted only when every search booked a
bit-identical ledger. Reproduce with
`cargo run --release -p taffeta-waveguide --features obvhs --example obvhs_bench`.

| Scene | Surfaces | `bvh` rays/s | `obvhs` rays/s | `obvhs-wide` rays/s | `obvhs / bvh` | `obvhs-wide / bvh` | `bvh / linear` |
|---|---:|---:|---:|---:|---:|---:|---:|
| slab 50 | 56 | 1 716 k | 1 766 k | 1 744 k | 1.03× | 1.02× | 2.05× |
| slab 100 | 106 | 1 774 k | 1 815 k | 1 780 k | 1.02× | 1.00× | 4.62× |
| slab 250 | 256 | 1 303 k | 1 494 k | 1 550 k | 1.15× | 1.19× | 11.3× |
| slab 500 | 506 | 1 036 k | 1 312 k | 1 265 k | 1.27× | 1.22× | 22.4× |
| slab 1000 | 1 006 | 818 k | 981 k | 926 k | 1.20× | 1.13× | 52.6× |
| slab 2500 | 2 506 | 585 k | 727 k | 683 k | 1.24× | 1.17× | 131× |
| slab 5000 | 5 006 | 353 k | 492 k | 452 k | 1.39× | 1.28× | 219× |
| slab 10000 | 10 006 | 331 k | 422 k | 391 k | 1.27× | 1.18× | 420× |
| cascade 40 | 43 | 1 607 k | 492 k | 495 k | 0.31× | 0.31× | 3.41× |

Nanoseconds per interaction: our tree 55–70 ns on the slabs (93 ns at 56
surfaces), the wide tree 45–55 ns (67 ns at 106 and 91 ns at 56), and on the
cascade 64 ns against 210 ns. Tree only (one `candidates` call per ray, no
trace): the wide query costs 36–44 % less and hands over 70 % fewer surfaces on
every slab (`2.0` against `7.0`), while on the cascade it hands over the same
43 surfaces and costs 12 % more. Memory is about half: `77` bytes per surface
against 136–149, and `775 128` against `1 490 632` bytes at 10 006 surfaces.
Build is not a differentiator at these sizes (`128 ms` against `112 ms` total at
10 006 surfaces; both are dwarfed by the shared `surface_bounds` pass).

Against our `Bvh` the wide tree wins 10–39 % above ~250 surfaces, is level below
~100, and loses by **3.2× on the cascade**. The span split changes nothing
beyond spread (`1.19×` against `1.15×` at 256 surfaces) and is neither the remedy
nor the cause of the cascade loss (`0.31×` with and without). The crossover is
about **200–250 surfaces**, with a ceiling of ~1.3×; scene shape matters more
than size, because at 43 surfaces the wide tree is 3.2× slower and at 56 it is
level.

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| Adopting `obvhs` as the default broad phase | 1.2–1.4× faster than `Bvh` above ~250 surfaces, but 3.2× slower on the crate's own 40-mirror cascade (43 surfaces) | would need a per-scene-shape heuristic nobody has a measurement for | **kept opt-in**: feature `obvhs` off, default search `Bvh` | `report §9` |
| Putting the wide tree behind a surface-count threshold | the cascade at 43 surfaces would fall on the wrong side of a rule meant to help | a threshold in `N` alone is wrong | no threshold; `ObvhsBroadPhase` is explicit | `report §8` |
| The span split as the cascade remedy | `0.31×` with and without; no change beyond spread | not the cause | kept as a second recipe only | `report §3`, §4, §7 |
| A higher `obvhs` share under `x86-64-v3` (AVX2/FMA) | everything measured on plain SSE2 | the split between PGO and `v3` is not known | **not measured**, first thing to test if a profile puts `Bvh` at the top | `report §9` |
| A hybrid walk: wide node test with children popped by entry distance | the cascade loss is an ordering loss (CWBVH orders by octant), the slab win a breadth loss | both could be had | **not built**; the one experiment worth a second day | `report §7`, §9 |
| Linear scan below 7 surfaces, `Bvh` at 7 and above | our own crossover holds here (`DEFAULT_MIN_SURFACES`) | nothing argues for moving it | kept | `report §8` |

### 5.24 Viewer refinement

The viewer's second pass in its own workspace (`viewer/`), commit `b07b717`;
report [`viewer/taffeta-viewer/refine-report.md`](../viewer/taffeta-viewer/refine-report.md)
and plan [`docs/viewer-plan.md`](viewer-plan.md). No engine number depends on
it.

The window shows four viewports — perspective, top (XY), side (XZ) and front
(YZ) — with maximize and a per-cell fit; orthographic cells use parallel rays
for picking and fit the mesh bounds in their own screen plane with separate
depth and zoom ranges, and the side view puts the optical Z axis horizontal.
All four share the scene buffers, device and queue; a view redraws only when its
camera, dimensions, render options or scene change, and the offscreen backend
reuses a bounded cache of render targets keyed by pixel dimensions. The right
pane configures the waveguide stochastic, beam and hero colour solvers,
converting to `TraceConfig`, `BeamConfig` and `HeroConfig` with solver-specific
enablement and validated ranges; **Reset defaults** restores the library limits
and **Run** bypasses the 300 ms input debounce. Colour, Sources and Hero batches
share a resizable bottom dock. Sources are Navette's D65 and named CIE
illuminants plus LED/laser RGB presets and custom RGB entries (peak wavelength,
FWHM, optional long-wavelength FWHM for a split Gaussian, relative integrated
power), with locked catalogue entries kept separate and duplicable by shifting
the table. The hero pane shows wavelength, PDF and weight per unit launch flux,
eight rows at a time with separate tick lanes and bidirectional table/plot
hover, 80-bin histograms for large schedules, and a fixed wavelength as a delta.
Inspector edits validate and rebuild geometry before committing, cover rigid
placement, conic and radial-asphere radius and conic constant, analytic
apertures, catalogue materials, simple-surface coatings and prism wall
behaviour (the pentaprism preset exposes it), and keep up to 64 edits per loaded
design with undo and redo. One token set drives light and dark themes;
`--check-glyphs` lists non-ASCII labels and checks font coverage. The per-user
configuration directory stores split fractions, theme, named trace presets and
custom sources.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Undo/redo depth per loaded design | 64 edits, redo cleared after a branch | exact | `viewer/taffeta-view/src/editing.rs::retains_64_edits_and_clears_redo_after_a_branch` | `b07b717` |
| Sequential inspector edits reach geometry and reject invalid values | geometry rebuilt before commit | exact | `…/editing.rs::sequential_edits_reach_geometry_and_reject_invalid_values` | `b07b717` |
| Prism wall-behaviour edit | rebuilds the analytic interaction | exact | `…/editing.rs::prism_wall_edit_rebuilds_the_analytic_interaction` | `b07b717` |
| Orthographic fit uses projected extent and margin; orthographic rays are parallel and project to the cursor | exact | exact | `…/camera.rs::orthographic_fit_uses_projected_extent_and_margin`, `…::orthographic_rays_are_parallel_and_project_to_the_cursor` | `b07b717` |
| Hero table matches the engine's hero wavelengths; preview normalizes both curves over the display band | exact | exact | `…/hero.rs::table_matches_engine_hero_wavelengths`, `…::preview_normalizes_both_curves_on_the_display_band` | `b07b717` |
| Source editor round trip and catalogue/custom flag resolution | exact | exact | `…/sources.rs::sources_round_trip`, `…::flags_resolve_to_catalogue_or_custom_entries` | `b07b717` |
| Viewer workspace tests and gates | 38 workspace tests; formatting, Clippy with warnings denied and the release build pass | — | `viewer/` workspace | `b07b717` |

#### Benchmarks

Release build on Windows, Ryzen 9 5950X and RTX 3090; 40-mirror cascade; median
of 21 forced redraws per layout after five warmup frames. Each timing includes
wgpu submission, synchronous readback and creation of the GPUI image for every
visible cell; display presentation is outside the timer. Reproduce with
`taffeta-viewer --preset cascade --dark --benchmark-views`.

| Visible cells | Median redraw |
|---|---:|
| 1 maximized | 3.26 ms |
| 4 cells | 2.51 ms |

The `refine-*` dark and light screenshot pairs in
`viewer/taffeta-viewer/screenshots/` record the four cells, a maximized
perspective cell, the ray-tracer config, docked colour maps, the source editor,
a 64-batch hero plot and table, Cooke triplet inspector fields and pentaprism
wall controls.

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| Separate light and dark palettes | one token set now drives native controls, pane headers, chart axes, spectra, chromaticity curves, viewport background and grid; the title bar follows the palette, including on Windows | data-driven wavelength, detector sRGB and metric colours stay as data | one shared light/dark token set | `report` intro |
| Editing imported coating stacks or polygon vertices in the inspector | simple coatings are bare interfaces or ideal reflection fractions; imported stacks and polygon vertices retain their library representations | the inspector cannot change an imported stack | documented limit | `report` "Verification and limits" |
| Re-importing the same file as an undo source | importing the same file reloads the prescription from disk | — | documented behaviour; undo/redo covers in-memory edits | same |
| Automating the Windows capture through Orca's accessibility provider | the provider failed to start the executable | verification path failed | `xcap` captures the viewer; reviewed captures show both themes, dock and editable fields | same |
| Zero-copy GPUI viewport and STEP export | readback path stays; no `truck` dependency | not built | left in plan V6 | `docs/viewer-plan.md` V6 |

### 5.25 Coating side, the in-coupling prism as a part, and the cascade on the facet builder

Commit `bd4f01d`; report [`docs/coating-side-report.md`](coating-side-report.md).
A `Coating` calls the surface's **front** its local `−z` side, the side a ray
travelling along local `+z` arrives from; that is what `Hit::front_face` means,
set from `ray.direction · geometric_normal < 0` with the geometric normal
pointing toward local `−z`. Layer stacks are listed first layer first from the
front, so a ray from the back sees the films reversed and asks
`Coating::response(..., front = false)`. `FacetSpec`'s documentation had said the
opposite ("the coating's front points this way") and was corrected in place;
nothing caught it because every earlier fixture was side-symmetric.

Navette lists layers from the incident medium toward the exit along its own
`+z`, so a stack's front is `S11`/`S21` and its back `S22`/`S12` of the same
matrix with the two media swapped. `LayerStack::to_navette(front = false, ..)`
reverses the films and `CoatingLut` keeps sides 0 and 1; the audit of that
mapping came out clean, pinned for the exact solve and the table.

`CoatingSide` is `Front`, `Back` or `FacingDirection(Vec3)` (the `−v` side);
`is_reversed`, `orient` and `flipped` resolve it, and `Reversed` flips `front` in
all four doors — `response`, `amplitudes`, `try_response`, `answer` — passing
`is_bare_fresnel` and `name` through. `orient` returns the coating itself, the
same `Arc`, when the sides agree, so `Front` costs what it did and geometry is
never flipped. `FacetSpec` and `FacetRow` carry `side` (default `Front`), cascade
mirrors and `MirrorSpec` do too, and `WallBehaviour::Coated { coating, side }`
gives a rim its side. `coat_faces` keeps one stack read from each face's own
front; `coat_bottom` and `coat_top` take a stack listed from the ambient side,
the top face installing it behind `Reversed`.

The in-coupling prism is now a part in `crates/taffeta-waveguide/src/coupler.rs`:
`GuidedBeam::{Momentum, Angle}`, `IncouplingPrism::at_face(edge, prism,
guided, tilt_deg, wavelength_nm)` with `launch(plate_index)`, a non-exhaustive
`Coupler` enum and `FacetArray::attach`. `attach` replaces the wall standing on
that edge — or fills the hole left by `EdgeWalls::open_edge` — keeping the wall's
surface id and scene length, and a second attach is refused. It is one
refractive interface with the plate on its front (local `−z`, the plate's
inside) and the prism on its back; `Scene::replace` is the primitive beneath it.
`CascadeBuilder` now builds through `FacetArrayBuilder`, overriding only no rim
unless `.walls(..)`, no in-coupler and `facet_label: "mirror"`; fields, ids,
names and order are unchanged, and the 40-mirror cascade is bit-identical.

**Correction: the interface media.** `IncouplingPrism::surface` had been built
`SceneSurface::new(surface, prism, plate)` since `d1f754b`, putting the prism on
the front; the fix swaps the two `Arc`s to plate-front / prism-back. A launch
ray inside the prism arrives on the back, so the tracer takes `media(false) =
(prism, plate)` with `n1 = 1.70, n2 = 1.75` — the inverse of `launch`'s map.
With the media swapped the interface composed the refraction with itself, and a
design momentum of **1.40 arrived at 1.3507252762758684** (50.56° against
53.13°); it now arrives at **1.3999999999999997** over five launch rays, two
ulps of 1.40. The face's media are `(1.75, 1.70)` front/back. Every traced
number of the reflective facet family was regenerated, and the bench film grade
moved from **20 → 50 nm to 30 → 60 nm**.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Asymmetric lossy stack: `R` differs by side, power `T` agrees (SiO2 k = 0.03 / TiO2 / SiO2, cos θ = 1 … 0.5) | `R` differs by `0.030–0.048`; `T` agrees to `1.2e-15`; `R + T < 1` both sides | 1e-12 | `crates/taffeta-waveguide/tests/coating_side.rs::an_asymmetric_lossy_stack_reflects_differently_from_each_side_and_transmits_alike` | `bd4f01d` |
| A facet asks its stack from the arriving side | traced `delivered` = stack `R`, `escaped` = stack `T` at the flag geometry implies; `Back` uses `front = false` | exact | `…/coating_side.rs::a_facet_asks_its_stack_from_the_side_the_beam_arrives_from` | `bd4f01d` |
| A facet row carries its side to every facet | two-facet eye reads `R + T·R` | 1e-12 | `…/coating_side.rs::a_facet_row_carries_its_side_to_every_facet` | `bd4f01d` |
| A cascade mirror asks its stack from the side its tilted normal implies | `Back` and both `FacingDirection`s agree with `Front`/`Back` bit for bit | exact | `…/coating_side.rs::a_cascade_mirror_asks_its_stack_from_the_side_the_beam_arrives_from` | `bd4f01d` |
| `FacingDirection(normal)` ≡ `Front`, `FacingDirection(−normal)` ≡ `Back` | all ledger buckets and hits equal | bit for bit | `…/coating_side.rs::facing_direction_matches_front_and_back_bit_for_bit` | `bd4f01d` |
| Faces list their stack from the ambient side; `coat_faces` still reads the raw stack on the top face; array faces bit-identical to the slab's | matches direct evaluation at normal incidence | exact | `…/coating_side.rs::the_faces_list_their_stack_from_the_ambient_side` | `bd4f01d` |
| Cascade forwards its face coatings | answers with the slab's numbers | exact | `…/coating_side.rs::the_cascade_forwards_its_face_coatings` | `bd4f01d` |
| A polarized trace reads the same side | s and p deliver `rs`/`rp` from both sides; scalar reads `(rs+rp)/2` | exact | `…/coating_side.rs::a_polarized_trace_reads_the_same_side` | `bd4f01d` |
| `CoatingSide::Front` default leaves the coating alone | same `Arc`, bit-identical to before | exact | `…/coating_side.rs::a_facet_specs_side_defaults_to_leaving_the_coating_alone` | `bd4f01d` |
| Slab face between different media: power `T` equal at conjugate angles, `R` differs | `T` to `1e-12`, `R` differs by `0.055` at normal and never below `0.02`, field powers differ by `> 0.1` and flux factors by `> 0.1`; top-face hit is back, media `(air, glass)`, amplitudes equal Navette's back port | 1e-12 | `…/coating_side.rs::a_slab_face_with_different_media_transmits_alike_and_reflects_differently` | `bd4f01d` |
| Back-side hit is Navette's back port for exact coating and `CoatingLut` | exact bit for bit; LUT side 1 at 4 off-node cosines × 3 off-node wavelengths within `1.1e-4` against `2.6e-3` amplitude and `2.2e-5` against `5.2e-3` power, `fallbacks() == 0` | LUT's stated error | `…/coating_side.rs::a_back_side_hit_is_navettes_back_port_for_the_exact_coating_and_the_lut` | `bd4f01d` |
| A coated rim defaults to the plate's side | default equals `Front` bit for bit; asymmetric stack `R = 0.18242830502655918` plate side against `0.1717875203153403` outside | 1e-12 | `…/coating_side.rs::a_rim_carries_its_stack_from_the_plate_side_by_default` | `bd4f01d` |
| A `MirrorSpec` becomes the facet its tilts describe | six tilts match `Frame::from_tilts_deg` to `< 1e-15`; the cascade's single tilt bit for bit | 1e-15 | `crates/taffeta-waveguide/src/plate.rs::tests::a_mirror_becomes_the_facet_its_tilts_describe` | `bd4f01d` |
| Coupler interface takes the wall's slot; scene keeps length; face is plate front / prism back | front `1.75`, back `1.70`; other three walls untouched | exact | `crates/taffeta-waveguide/tests/coupler.rs::the_interface_takes_the_wall_s_slot_and_the_scene_keeps_its_length` | `bd4f01d` |
| One surface in the end face; 5 × 5 grid launches meet it first, next hit is a face or facet | one surface, no double hit, no gap | exact | `…/coupler.rs::a_launch_ray_meets_the_interface_once_with_no_twin_behind_it` | `bd4f01d` |
| Nine traced launch rays cross the interface once per path; ledger closes | no same-point double hit, imbalance `< 1e-12`, guided beam reaches the eye | 1e-12 | `…/coupler.rs::a_traced_launch_crosses_the_interface_once_and_keeps_its_ledger` | `bd4f01d` |
| `open_edge` hole takes the interface; second attach refused; slab/cascade refuse a partial rim naming the edge | — | exact | `…/coupler.rs::an_open_edge_takes_the_interface_into_its_hole`, `…::a_plate_has_one_way_in`, `…::a_slab_and_a_cascade_refuse_a_rim_with_a_hole_in_it` | `bd4f01d` |
| Launch maths against the old coupling-face expressions, 24 (momentum × tilt) cells | 20 succeed bit for bit, 4 refused by both with unchanged messages; `Momentum(m)` ≡ `Angle(asin(m/n))` to `1e-15`; follows all four edges | 1e-15 | `…/coupler.rs::the_launch_is_the_maths_the_coupling_face_used`, `…::the_angle_and_the_momentum_are_the_same_beam`, `…::the_interface_follows_the_edge_it_is_put_on` | `bd4f01d` |
| Launch must cross from the prism into the plate, all edges | valid tilt crosses; `θ`, `θ + 5°`, `±90°`, `NaN` refused with `InvalidParameter` | exact | `…/coupler.rs::a_launch_must_cross_from_the_prism_into_the_plate` | `d5b98f6` |
| Design momentum survives the interface | `1.3999999999999997` over five launch rays (two ulps); was `1.3507252762758684` (50.56° against 53.13°) | 1e-12 in the test | `…/coupler.rs::the_interface_refracts_the_launch_onto_the_guided_beam` | `bd4f01d` |
| Python `Material.constant(name, index, extinction = 0.0)` and asymmetric stack | front `R = 0.233157936890813` against back `0.310862342374130` (difference `0.0777`); `T = 0.633648431090172` both ways to `6e-16` | 1e-12 | `crates/taffeta-py/tests/test_coating_side.py` (8 passed); full suite `137 passed` | `bd4f01d` |

#### Benchmarks

The cascade's `BeamTracer::trace_field`, release, median of 7 timed runs per
invocation, 16 interleaved invocations of each binary (before, after, before,
after …):

| Build | Median (ms) | Mean (ms) | sd (ms) | Min | Max |
|---|---:|---:|---:|---:|---:|
| before | 0.9120 | 0.9154 | 0.0404 | 0.8740 | 1.0380 |
| after | 0.9105 | 0.9147 | 0.0374 | 0.8560 | 1.0060 |
| `01d8b3f` (extraction) | 0.9432 | 0.9360 | 0.0272 | 0.8693 | 0.9689 |
| this tree (extraction) | 0.9327 | 0.9317 | 0.0318 | 0.8727 | 0.9942 |

Median ratio after/before `0.998` (paired difference `−0.0007 ± 0.0158 ms`) and
`0.989` for the extraction (`−0.0043 ± 0.0111 ms`) — within noise. The cascade
fingerprints are identical to the character apart from timing fields: 47
surfaces, same ids, names, roles, media, frames bit for bit; scalar trace
`delivered 0.00150230124989143`, `abs 2e-19` (first probe), 83 interactions,
polygon signature `0x4d62ba432b93f878`; the extraction's 2 × 2 mm launch probe
gave `delivered 0.293955506214636`, 2 detector beams, signature
`0x9354e9b15e8642fd`, and the facet-array probe kept the same 14 surfaces, frames,
coupler id `10` and path fold `0xb57b620b59273551`.

The corrected film grade was chosen on the corrected launch (`min/max` /
nine-point): old `20 → 50 nm` `0.315 / 0.315`; `25 → 55` `0.386 / 0.386`;
`25 → 60` `0.374 / 0.374`; **`30 → 60`** `0.466 / 0.466`; `30 → 65`
`0.456 / 0.456`; `35 → 65` `0.386 / 0.559`. The old grade delivers `0.4102`
with nine-point `0.315`, where a flat 50 nm film reads `0.502`.

**Correction: what the media swap moved (old → new).**

| Where | What | Before | After |
|---|---|---|---|
| `tests/facet_array.rs` | film grade | `20 → 50 nm` | `30 → 60 nm` |
| same | `R` in the 63.43° out-coupling band | `1.85 → 10.84 %` (s 1.95 → 11.35, p 1.76 → 10.34) | `4.10 → 15.11 %` (s 4.31 → 15.77, p 3.90 → 14.44) |
| same | `R` in the 10.30° ghost band | `0.36 → 1.82 %` | `0.77 → 2.33 %` |
| `the_facet_array_is_a_reflective_waveguide` | 40 facets, 25 rays at `1e-4`: delivered / edge / escaped / cutoff | `0.4970 / 0.2912 / 0.1785 / 3.34e-2` | `0.5270 / 0.2102 / 0.2068 / 5.59e-2` |
| same | interactions per ray; deliveries per ray | `836`; `11.8` | `884`; `12.0` |
| `the_out_coupled_pupil_is_roughly_uniform` | min/max; nine-point | `0.358`; `0.464` | `0.466`; `0.466` |
| same | ungraded min/max; nine-point | `0.088`; `0.323` | `0.112`; `0.321` |
| `the_tree_size_table` (release) | 40 facets, interactions/ray at `1e-4 / 1e-6 / 1e-8 / 1e-10` | `794 / 6 660 / 102 681 / 924 471` | `880 / 12 238 / 200 820 / 2 914 973` |
| same | 30 facets | `507 / 4 862 / 51 300 / 436 188` | `539 / 7 840 / 80 108 / 1 177 374` |
| same | 20 facets | `264 / 2 473 / 15 233 / 117 420` | `285 / 3 609 / 20 200 / 260 114` |
| same | 10 facets | `107 / 665 / 1 995 / 9 703` | `117 / 888 / 2 545 / 18 096` |
| same | 2-D array, 26 facets | `2 109 / 28 079 / 339 799 / 5 647 679` | `2 118 / 29 605 / 359 499 / 6 191 992` |
| `tests/differentials.rs`, polarized H2 | deterministic pupil grid | `16 × 16` | `64 × 64` (then superseded by §5.26) |
| same | reference differential energy; roulette 24 batches × 64 rays | `0.146107`; `0.146331 ± 0.000079` | `0.137028`; `0.137300 ± 0.001287` |
| `tests/irradiance_tubes.rs`, 40-facet case | sheets | `≥ 40` (bound passed) | `30` (then tightened in §5.26) |
| `taffeta-py/tests/test_facets.py` | delivered / edge / escaped / cutoff | `0.496964 / 0.291155 / 0.178462 / 3.342e-2` | `0.527050 / 0.210240 / 0.206799 / 5.591e-2` |
| same | interactions per ray; uniformity min/max, nine-point | `836.2`; `0.358, 0.464` | `883.6`; `0.466, 0.466` |
| same | ungraded min/max, nine-point; stacks' `R` out band; ghost band | `0.088, 0.323`; `0.0185, 0.1084`; `0.0036, 0.0182` | `0.112, 0.321`; `0.0410, 0.1511`; `0.0077, 0.0233` |
| `facet_waveguide.py` | uniformity line | `min 0.0354 max 0.0988, min/max 0.358` | `min 0.0450 max 0.0966, min/max 0.4658` |

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| A facet whose front is the normal's own side | `FacetSpec`'s doc said so, but `Hit::front_face` is the local `−z` side; side-symmetric fixtures hid the error | a flipped `front` changes no number until a stack is asymmetric | documentation and rule corrected in place | `report §1` |
| The in-coupling face with prism on the front and plate on the back | a 1.40 design momentum arrived at 1.3507 because the refraction composed with itself | every traced number of the reflective facet family | swapped to plate front / prism back; facet numbers regenerated | `report §6` |
| Keeping the old `20 → 50 nm` film grade on the corrected launch | delivers `0.4102` with nine-point `0.315` against `0.502` for flat 50 nm | the fixture's own "grading is what does it" claim would fail | replaced by `30 → 60 nm` | `report §6` |
| Reversing geometry to change a coating's side | would move surface frames and ids | — | `orient` wraps the coating (`Reversed`) or returns the same `Arc`; geometry never flips | `report §2` |
| A second coincident face for the in-coupler | a launch ray would see a double hit or a gap | — | `attach` replaces the wall, or fills an `open_edge` hole | `report §2`, §5 |
| Silently renumbering walls when a rim has a hole | `SlabBuilder`/`CascadeBuilder` walls are a flat `Vec` | would mis-index ids | refuse a partly open rim and name the edge | `report §2`, §3 |
| `Material.constant` taking a real index only | the binding fixture's lossless stack between equal media is symmetric, so both sides read the same `R` to `3e-16` | a side test that could not fail | added `extinction = 0.0`; fixture uses `k = 0.03` | `report §7` |

### 5.26 Coating-side audit: wedge check, Sobol reference and honest fixtures

Commit `d5b98f6`; report [`docs/coating-side-audit.md`](coating-side-audit.md),
auditing `bd4f01d` with release Rust 1.100.0 on Windows and a rebuilt release
Python wheel. The audit found the corrected media order right, and needed
changes in the wedge launch validation, the tensor-grid H2 reference, the
film-grade uniformity claim and the tube-sheet and Stokes-parity tests, plus two
open bugs that the next commit closed — scalar re-weighting ambiguous past
depth 11 and detector Stokes summed in per-hit bases (§5.27, §5.28).

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Coupler launch validation: equal indices, 60° wedge at the 53.13° design | old solver returned the guided ray unchanged with `g·a ≈ +0.1196`, so a back-side launch could not hit the face; fix validates the outward tilt range and requires both prism and guided directions to cross toward the plate | refusal is `Error::InvalidParameter` | `crates/taffeta-waveguide/tests/coupler.rs::a_launch_must_cross_from_the_prism_into_the_plate` (all edges, valid/grazing/reversed/invalid tilts) | `d5b98f6` |
| Corrected geometry of the facet bench (`t = 1.5 mm`, facet tilted 26.5651°) | same-face bounce pitch `2 t tan θ` = `4.0000 mm` at 53.1301° against `3.64184 mm` at 50.5197°; main-pass incidence 63.43495° against 66.04537°; glass–SiO2 critical angle `asin(1.46/1.75) ≈ 56.54°`; rise sweeps `1.250 mm` against `1.071 mm` | — | `docs/coating-side-audit.md` §1 | `d5b98f6` |
| Single-layer power averages at 20 / 30 / 50 / 60 nm at the design angle | `1.852 % / 4.102 % / 10.844 % / 15.108 %`, against `2.438 % / 5.374 % / 13.999 % / 19.322 %` at the old main-pass angle | — | audit §1 | `d5b98f6` |
| Film-grade fixture now compares worst-bin uniformity at the same mean film thickness (`45 nm`) | `30 → 60 nm` min/max `0.465841` beats flat-45 `0.272844`; its nine-point `0.466365` is below flat-45's `0.552154`; the separate nine-point floors stay (`min/max > 0.3`, nine-point `> 0.4`) | test assertion | `crates/taffeta-waveguide/tests/facet_array.rs::the_out_coupled_pupil_is_roughly_uniform` | `d5b98f6` |
| Polarized H2 differential reference, fixed Sobol pupil | 16,384 fixed Sobol launch points, cutoff `6.4e-6` of each input ray's weight; `roulette=0.137300 +/- 0.001287 vs det=0.135580 (rel=1.269%)`, inside the existing tolerance | existing tolerance | `crates/taffeta-waveguide/tests/differentials.rs::polarized_h2_facet_array_differentials_match_roulette_ci` | `d5b98f6` |
| Scalar table's old single-weight default on the depth-12–14 deliveries (found by audit) | depth 10/11 exact `1.74e-18`; depth 12 `0.074743653480074` against trace `0.074747060668729` (error `1.70e-6`); depth 13 `0.088136717716977` against `0.088140124905633` (`1.70e-6`); depth 14 `0.088304054018184` against `0.088308894054540` (`2.42e-6`) | — | audit §3; fixed in §5.27 | `d5b98f6` |
| One depth-12 delivered beam under the old table | traced `5.544423719e-5`, reconstructed from first-observed weights `5.203704853e-5`; Fresnel `R = 0.0743801653` normal against `0.0797092035` at `cos θ = 0.936`, and `R·(1 − R)` ratio `0.93854747` matches the power ratio | — | audit §3 | `d5b98f6` |
| Tube sheets on the 40-facet fixture, 12²/24² grids, cutoff `1e-5` | corrected: `30/30` and `66/66` keys/sheets; swapped old launch: `53/53` and `84/84`; 12² corrected delivered `0.367661125029`, swapped `0.420720982822`; 24² corrected `0.355380007476`, swapped `0.420795914291` | exact key count | `crates/taffeta-waveguide/tests/irradiance_tubes.rs::forty_facet_cascade_reports_sheets_torn_tubes_and_closes_energy` asserts `sheet_count == paths.len()` and a `>= 25` coverage floor | `d5b98f6` |
| Detector Stokes mixed-basis probe (found by audit) | normal hit `(0.5, −0.5, 0, 0)`, oblique hit `(0.5, +0.5, 0, 0)` for the same y field; old deposit `(1, 0, 0, 0)`, recomputed in detector axes `(1, −1, 0, 0)` to round-off | 1e-14 | audit §5; fixed in §5.28 | `d5b98f6` |
| Python facet Stokes test's old S1 deficit | maximum absolute deficit `0.000237369886`, about `0.155 %` of the brightest-bin `S0`; largest per-bin relative deficit `77.7 %` in a dim bin | — | audit §5; fixed in §5.28 | `d5b98f6` |

#### Benchmarks

No timing benchmark in this audit; it re-ran the targeted fixtures and the
ignored release `the_tree_size_table`, which reproduced all 20 corrected
interaction counts including `2 914 973` (40 facets, `1e-10`) and `6 191 992`
(the two-axis fixture, `1e-10`). The two measured sweeps it reports:

| Film (nm) | Delivered, cutoff `1e-6` | Min/max | Nine-point |
|---|---:|---:|---:|
| `20 → 50` | 0.410155 | 0.314748 | 0.314748 |
| `30 → 60` | 0.529483 | 0.465841 | 0.466365 |
| `30 → 65` | 0.554422 | 0.455548 | 0.455548 |
| flat 45 (matched mean) | 0.537400 | 0.272844 | 0.552154 |
| flat 50 | 0.587103 | 0.206266 | 0.502444 |
| flat 60 (previous control) | 0.665414 | 0.111358 | 0.316361 |

| Pupil samples | Differential map | Raw in-box | All-detector |
|---|---:|---:|---:|
| `8²`, fixed cutoff | 0.146463 | 0.164831 | 0.683188 |
| `16²`, fixed cutoff | 0.146107 | 0.164831 | 0.683216 |
| `32²`, fixed cutoff | 0.127285 | 0.123683 | 0.682798 |
| `64²`, fixed cutoff | 0.137028 | 0.133955 | 0.682995 |
| `128²`, fixed cutoff | 0.137057 | 0.133971 | 0.682205 |
| `256²`, fixed cutoff | 0.134646 | 0.133925 | 0.682115 |
| `32²`, scaled cutoff | 0.127288 | 0.123685 | 0.682827 |
| `256²`, scaled cutoff | 0.134686 | 0.133965 | 0.682973 |
| `512²`, scaled cutoff | 0.135879 | 0.133968 | 0.682999 |
| Sobol 1,024, fixed cutoff, seeds 9/10/11 | `0.135253–0.135867` | `0.133963–0.133965` | `0.682957–0.682969` |
| Sobol 16,384, scaled cutoff, seeds 9/10/11 | `0.135579–0.135582` | `0.134167–0.134207` | 0.682992 |

With a fixed absolute cutoff, 512² samples lost real paths: all-detector power
fell to `0.659071`; the test now scales the cutoff with the launched power per
ray.

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| A tensor-grid deterministic reference for polarized H2 | 16² read `0.146107`, 32² dipped to `0.127285`, while all-detector barely moved (`0.682995` at 64²); raw in-box sum dipped even with differential spreading bypassed | the grid repeated the same transverse samples across the facet span against abrupt path cuts | replaced by 16,384 fixed Sobol points with scaled cutoff | `audit §2` |
| Keeping the old film grade after the launch fix | old `20 → 50 nm` read `0.4102`, nine-point `0.315`, against flat-50 `0.502`; the fixture's claim would be false | — | `30 → 60 nm` adopted; audit narrows the claim to worst-bin uniformity | `audit §1` |
| Calling the old grade "worse than doing nothing" | old `20 → 50` min/max `0.314748` beats old flat-50 `0.206266`; it loses on nine-point (`0.314748` against `0.502444`) | blanket reading unsupported | tests compare min/max at equal mean film thickness and keep the separate nine-point floor | `audit §1` |
| Keeping `FACET_SCALAR_DEPTH = 11` as the fix for the ambiguous table | avoids a real silent error, but discards valid ghost deliveries from depth 12 on | coverage would stay truncated | fixed properly by incidence-aware keys in `acb5f6b`, depth back to 14 (§5.27) | `audit §3` |
| Leaving the Stokes test at an inequality `\|S1\| ≤ S0` | the inequality is valid for sums of physical Stokes vectors, but cancellation is a coordinate artefact of summing mixed bases | does not give a detector frame | fixed by detector-axis rotation in `acb5f6b` (§5.28) | `audit §5` |
| Reading `sheets` as bounded by the facet count | 24² corrected launch finds `66` sheets on 40 facets | the overlap explanation needed changing | test checks keys and uses `>= 25` only as a coverage floor | `audit §4` |
| A fixed absolute `energy_cutoff` while raising pupil sample count | at 512² all-detector power fell to `0.659071`; the cutoff removed more real paths | the sample sweep measured the cutoff, not the map | scale cutoff with launched power per ray | `audit §2` |
| A launch with `g·a ≥ 0` allowed through | `launch` could return a ray that cannot cross into the plate | a wrong launch direction on a tilted wedge | tilt-range and crossing validation added for every edge | `audit §0` |

### 5.27 Incidence-aware scalar re-weighting

Commits `acb5f6b` (incidence keys), `891c48a` (cost benchmark), `b12f53d`
(compact table and shared signature history); reports
[`docs/reweight-stokes-report.md`](reweight-stokes-report.md),
[`docs/reweight-perf-report.md`](reweight-perf-report.md) and
[`docs/reweight-optimize-assessment.md`](reweight-optimize-assessment.md).

The scalar and spectral re-weight tables now track incidence cosine and side
per query through tracing, merging and evaluation, so a delivered path that
meets one `EventKey` at two angles is exact. Cosines use their full
floating-point bits. Public `ScalarDesign` still assigns one absolute weight to
all queries under an `EventKey`, so overrides broadcast to every incidence query
of that event; the Rust event list and Python design keys/diagnostics keep the
public events, `default_weights()` reports a representative delivered weight per
event, and each query retains its own default internally. Construction checks
only delivered queries, refuses conflicting delivered weights above 32 machine
epsilons relative with the public key named, and also checks that the signature
reconstructs the traced detector power. `FACET_SCALAR_DEPTH` is back to 14.

The optimization leaves exactness unchanged: compact storage keeps extra
incidence defaults only for multi-angle keys, maps public events to default
slots and remaps term indices to compact weight slots, while preserving the
conflict/reconstruction checks, cell entries and multiplication order; signature
history is shared as `Rc<Vec<(SignatureEvent, u32)>>` across worklist clones with
content-based `Hash`/`PartialEq`.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Eight-facet depth sweep, 10–14 | beams `2 / 3 / 7 / 13 / 22`; scalar power `0.047183619088395` (10), `0.047414634673160` (11), `0.074747060668729` (12; old table `0.074743653480074`), `0.088140124905633` (13; old `0.088136717716977`), `0.088308894054540` (14; old `0.088304054018184`) | 1e-12 | `crates/taffeta-waveguide/tests/beam_reweight.rs::eight_facet_scalar_and_spectral_reweight_match_the_depth_sweep`, `…::scalar_reweight_matches_full_retrace_to_1e_12_on_cascade_and_facets` | `acb5f6b` |
| Scalar cell error, `MergePolicy::None`; `MergePolicy::Signature`; spectral XYZ cell error, depth 10–14 | max `1.73e-18`; max `3.64e-17` (`2.05e-17` at depth 10); max `2.60e-18` (`8.67e-19` at depth 10) | 1e-12 (test tolerance) | same | `acb5f6b` |
| A delivered query that needs two weights is refused | custom interaction emits `0.25` and `0.75` transmitted branches; error contains `conflicting scalar weights` and the public `EventKey` | 32 machine epsilons relative | `…/beam_reweight.rs::scalar_reweight_refuses_a_conflicting_delivered_query` | `acb5f6b` |
| Exactness after compact table and shared history | depth sweep 10–14 against full retrace: cell errors `1.73e-18` (None), `3.64e-17` (Signature), spectral XYZ `2.60e-18`; conflict refusal and polarized six-state `1e-12` checks pass | 1e-12 | same family | `b12f53d` |
| Compact table shape and bytes, baseline `891c48a` → Share | 40 mirrors None/Signature `26 / 26 / 0` queries/events/extras, `6 328 → 5 272` bytes; 8 facets both `54 / 15 / 2`, `8 808 → 6 536`; 40 facets None `25 / 12 / 9`, `4 024 → 3 112`; Signature `25 / 12 / 8`, `4 024 → 2 984` | — | `docs/reweight-optimize-assessment.md` §"Scalar construction and retained storage" | `b12f53d` |
| Cell entries and multiplication order preserved | cell entries `40`, `66`, `16` unchanged; conflict, reconstruction and S0 results preserved | exact | same | `b12f53d` |

#### Benchmarks

Incidence-aware cost, A = `d5b98f6`, B = `acb5f6b`; release, nine fresh processes
per revision with alternating AB/BA order, `RAYON_NUM_THREADS=1`, median
`[min, max]`; values are medians, B/A from unrounded medians.

| Fixture / policy | Build A → B (µs) (B/A) | Evaluation A → B (µs/design) (B/A) | Table bytes A → B (B/A) |
|---|---|---|---|
| 40 mirrors / None | `369.306 → 391.988` (1.061×) | `2.151 → 2.120` (0.986×) | `5 024 → 6 328` (1.260×) |
| 40 mirrors / Signature | `400.128 → 453.672` (1.134×) | `2.135 → 2.167` (1.015×) | `5 024 → 6 328` (1.260×) |
| 8 facets / None | `1 182.319 → 1 318.159` (1.115×) | `1.483 → 2.593` (1.748×) | `5 232 → 8 808` (1.683×) |
| 8 facets / Signature | `1 765.581 → 2 249.928` (1.274×) | `1.453 → 2.590` (1.782×) | `5 232 → 8 808` (1.683×) |
| 40 facets / None | `920.350 → 957.516` (1.040×) | `1.189 → 1.582` (1.331×) | `2 720 → 4 024` (1.479×) |
| 40 facets / Signature | `882.681 → 1 030.831` (1.168×) | `1.179 → 1.545` (1.311×) | `2 720 → 4 024` (1.479×) |

The scalar build rose 4–27 % and facet evaluation 31–78 % (about `0.37–1.14 µs`);
the cascade evaluation stayed within 2 %, the three-wavelength sweep followed the
same pattern, and polarized and native M1c spectral tables matched in size with
median build and evaluation within 9 %. The trace accounts for `436 µs` of the
`484 µs` eight-facet Signature build increase and `141 µs` of the `148 µs`
40-facet increase; `FACET_SCALAR_DEPTH` tests see 66 entries at 8 facets against
54 before.

Optimization against `891c48a` (release, nine fresh processes per revision,
paired blocks, pinned to logical CPU 31, medians):

| Fixture / policy | Baseline (µs) | Weights (×) | Share (×) |
|---|---:|---:|---:|
| 40 mirrors / None | 2.198 | 1.664 (0.759) | 1.669 (0.759) |
| 40 mirrors / Signature | 2.287 | 1.533 (0.669) | 1.542 (0.674) |
| 8 facets / None | 2.764 | 1.296 (0.467) | 1.373 (0.497) |
| 8 facets / Signature | 2.723 | 1.289 (0.470) | 1.408 (0.517) |
| 40 facets / None | 1.687 | 1.188 (0.711) | 1.189 (0.705) |
| 40 facets / Signature | 1.636 | 1.166 (0.706) | 1.195 (0.731) |

The Axes-only block moved scalar evaluation only by rule-out noise (0.98–1.04).
Weights reduces evaluation to `0.47–0.76×` of baseline; Share keeps the same
evaluation code and its `5–9 %` shift on eight facets is code placement. Share's
build ratio: 40 mirrors None `407.36 → 405.03 µs` (0.994), Signature
`478.95 → 464.78` (0.970); 8 facets None `1 440.23 → 1 401.41` (0.973),
Signature `2 418.74 → 2 287.70` (0.946); 40 facets None `1 030.31 → 1 019.46`
(0.990), Signature `1 107.03 → 1 085.14` (0.980). Signature trace falls 5.4 %
(8 facets), 2.0 % (40 facets) and 2.6 % (cascade); unmerged None stays within
noise. Net against `d5b98f6`: scalar build `1.03–1.21×` (down from
`1.04–1.27×`), scalar evaluation `0.68–0.96×` (down from `1.31–1.78×`), retained
bytes `1.05–1.25×` (down from `1.26–1.68×`).

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| Quantized cosine keys or coarser cosine bins | coarser keys could conflate valid defaults or cause false conflict refusals | less exact history | exact cosine bits used; scalar incidence keys use the bits directly | `audit §3`, assessment |
| Delaying trace-side incidence storage until a key has multiple angles | late promotion must preserve earlier observations and conflicts after merges; a single angle can still have conflicting weights | high exactness risk | not adopted | assessment "Candidates" |
| Dense scalar weight precompute / SIMD reassociation or fused multiply-add | lookup savings small; reassociation can change results | exactness risk on short products | not adopted; compact table keeps multiplication order | assessment "Candidates" |
| Fixing the ambiguous table by cutting `FACET_SCALAR_DEPTH` to 11 | avoids the bug but discards valid deliveries from depth 12 | loses coverage | rejected; incidence-aware table restores depth 14 | `audit §3`; `acb5f6b` |
| Checking only a trace-wide collision, or only a nondelivered path | a nondelivered path can win first insertion | wrong refusal or silent wrong weight | construction checks only delivered queries, refuses conflicts, reconstructs traced power | `audit §3` resolution |
| Memoizing a `Signature` extension at an optical hit | reuse must key the whole observation including position, side and weight | medium risk | not adopted | assessment "Candidates" |

### 5.28 Detector Stokes in detector axes

Commits `acb5f6b` (detector axes), `891c48a` (benchmark), `b12f53d` (cached
closed-form axis rotation), `736a146` (rotate the incidence Stokes vector
instead of re-projecting the field) and `8e350b39` (O1 direction-and-bin runs);
reports
[`docs/reweight-stokes-report.md`](reweight-stokes-report.md),
[`docs/reweight-perf-report.md`](reweight-perf-report.md),
[`docs/reweight-optimize-assessment.md`](reweight-optimize-assessment.md),
[`docs/stokes-rotation-report.md`](stokes-rotation-report.md) and
[`docs/o1-stokes-report.md`](o1-stokes-report.md).

The eyebox sums Stokes only after carrying each hit into the detector's
right-handed local x/y frame: the field is carried by the shortest rotation from
the incident direction to detector `+z` and read on detector x/y, with a
half-turn about x for incidence along `−z`. This power-preserving wide-angle
model leaves an incoherent orthogonal pair unpolarized; a fixed detector-plane
projection would favour one transverse polarization at oblique incidence and
would need a detector response model. `DetectorHit` carries the incident world
direction, `DetectorHit::stokes` stays in each hit's own incidence pair, the map
adds the transported Stokes incoherently, and each hit's original `S0` is
preserved.

`b12f53d` made the axis mapping closed form plus a 16-entry direct-mapped cache
keyed by all three exact direction bits; `736a146` replaced field projection
with a cached 2×2 basis rotation. The map is

```
S0' = S0
S1' = cos(2α) S1 + sin(2α) S2
S2' = sin(2α) S1 - cos(2α) S2
S3' = -S3
```

for the tracer's `(ŝ, p̂)` convention (`h = -1`), with `cos(2α)`, `sin(2α)` and
handedness cached per exact direction beside the detector axes. `S0` is copied
from `hit.stokes.s0` without arithmetic and stays byte-identical. Exact `+z`
skips the rotation; an aligned normal with `h = -1` skips the arithmetic and
applies only the handedness sign. The old field-projection path survives only
as the test-only oracle `stokes_by_field_projection`.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Two-beam audit probe: y-polarized field at normal and oblique hits | audit before: normal `(0.5, −0.5, 0, 0)`, oblique `(0.5, +0.5, 0, 0)`, old deposit `(1, 0, 0, 0)`; after `(1, −1, 0, 0)`; Rust probe prints `[1.0000000000000002, -1.0000000000000002, 0.0, 0.0]` | 1e-14 | `crates/taffeta-waveguide/tests/polarized.rs::detector_stokes_aligns_y_polarized_normal_and_oblique_hits` | `acb5f6b` |
| Malus law and unpolarized light at wide angles, tilted detector frame, incidence `0°, 15°, 70°, 125°, 180°` | `S0 = cos² θ`, `S1 = S0 cos(2θ)`, `S2 = S0 sin(2θ)` for polarizer angle θ; orthogonal pairs keep `\|S1\|, \|S2\|, \|S3\| < 1e-14` | 1e-14 | `…/polarized.rs::detector_stokes_obeys_malus_law_and_preserves_unpolarized_light_at_wide_angles` | `acb5f6b` |
| Python facet Stokes check | total `S0 = 0.41199568374914625`; S0 array SHA-256 `7cb373b3b6b021870412a18bfcb9aca32f0003c083f4401cbe6b452cefba0cdd` same as `d5b98f6`; max absolute S1 deficit `0.0002373698858990081 → 0.0`, then `S1 = -S0` asserted to `1e-15` | 1e-15 | `crates/taffeta-py/tests/test_facets.py::test_the_polarized_draw_keeps_the_stokes_mean` | `acb5f6b` |
| 40-facet weight-window unbiasedness in detector axes | 512 seeds for S1–S3: `1.04 / 0.52 / 0.49 SE` (was `0.60 / 2.99 / 0.59` in hit bases; S2 was `2.99 SE` at the original incidence readout and `3.04` in the detector frame over the same 256 seeds); scalar `1.82 SE` and S0 `2.04 SE` stay at 256 seeds | 3.0 SE | `crates/taffeta-waveguide/tests/weight_window.rs::unbiased_scalar_and_stokes_on_40_facet_array` | `acb5f6b` |
| Rotating incidence Stokes matches the field-projection oracle | 3 detector frames × 256 directions × 8 random complex states = `6,144` hits, including exact `±z`, near-normal and tilted; S0 bits match on every hit; worst S0-scaled component difference `1.14e-15` | `1e-14` | `crates/taffeta-waveguide/src/eyebox.rs::tests::rotating_incidence_stokes_matches_field_projection_for_random_states` | `736a146` |
| Exact-field hand check of the rotation sign | `S0' = S0`, `S1' = c S1 − h s S2`, `S2' = s S1 + h c S2`, `S3' = h S3`; tracer convention `h = −1` | derivation checked against oracle | `docs/stokes-rotation-report.md` "Sign convention" | `736a146` |
| O1 direction-and-bin runs match the per-hit deposit | 3 detector frames, two tilted; 24 beams × 40 hits each; directions exact `+z`, exact `−z` and random up to 89° from both sides; all beams overlap in a 4 × 3 map; three hit orders split over two `accumulate` calls; both binning modes. Energy map bit-identical to scalar `Eyebox`; `S0` bit-identical to the per-hit path; worst `S1`–`S3` difference `4.9e-17` of the cell's `S0` | `S1`–`S3` ≤ `1e-14` of `S0` | `eyebox::tests::summing_per_beam_and_bin_matches_the_per_hit_deposit` | `8e350b39` |

#### Benchmarks

Incidence-aware cost, A = `d5b98f6`, B = `acb5f6b`, 40-facet fixture, nine
fresh processes per revision, `RAYON_NUM_THREADS=1`, medians `[min, max]`:

| Operation | A (µs) | B (µs) | B/A |
|---|---:|---:|---:|
| Polygon beam trace, scalar | `925.559 [918.966, 936.125]` | `954.833 [951.333, 979.739]` | 1.032× |
| Polygon beam trace, polarized | `944.870 [937.841, 953.444]` | `968.380 [958.934, 985.666]` | 1.025× |
| Point ray trace, scalar | `1 408.420 [1 399.397, 1 433.309]` | `1 419.603 [1 411.086, 1 460.162]` | 1.008× |
| Point ray trace, polarized | `2 335.177 [2 305.886, 2 390.458]` | `2 327.738 [2 321.442, 2 349.334]` | 0.997× |
| Eyebox deposit, scalar (321 hits) | `2.932 [2.878, 3.203]` | `2.550 [2.510, 3.144]` | 0.870× |
| Eyebox deposit, Stokes (366 hits) | `3.916 [3.838, 4.143]` | `9.095 [8.979, 9.358]` | 2.323× |

The Stokes deposit added `5.18 µs` for 366 hits (`14.2 ns` per hit) to a
polarized point trace of about `2.33 ms`; polygon beam traces rose `2.5–3.2 %`
and point trace medians were within 1 %.

Optimization against `891c48a` (release, medians over nine processes, pinned to
logical CPU 31):

| Operation | Baseline | Axes | Weights | Share | Share / baseline |
|---|---:|---:|---:|---:|---:|
| Point trace, scalar, 321 hits (µs) | 1 510.5 | 1 498.6 | 1 512.6 | 1 521.1 | 1.007 (noise) |
| Point trace, polarized, 366 hits (µs) | 2 485.6 | 2 484.4 | 2 492.4 | 2 482.9 | 0.999 |
| Deposit scalar, 321 hits (µs) | 2.712 | 2.695 | 2.685 | 2.699 | 0.995 |
| Deposit Stokes, 366 hits (µs) | 9.709 | 8.137 | 8.065 | 8.133 | 0.838 |

Axes alone accounted for the `16 %` (`0.84×`) deposit reduction; against
`d5b98f6`'s `3.9 µs` deposit the optimized path was still about `2.1×`.

Stokes rotation, baseline `b12f53d` against `736a146`, existing ignored
`reweight_incidence_perf` harness (`beam_reweight`), release, fresh process per
sample, `RAYON_NUM_THREADS=1`, pinned to logical CPU 31 at high priority; nine
interleaved paired samples, medians `[min, max]`:

| Operation | Baseline `b12f53d` (µs) | After (µs) | After / baseline |
|---|---:|---:|---:|
| Stokes deposit, 366 hits | `8.1448 [8.0908, 8.9033]` | `6.1348 [6.0175, 6.2182]` | 0.7532 |
| Scalar deposit, 321 hits (control) | `2.7094 [2.6890, 4.5268]` | `2.7673 [2.7511, 2.9066]` | 1.0214 |

The Stokes deposit fell by about `25 %` (`−2.01 µs` per 366-hit batch); the
scalar control moved about `2 %` within noise (one baseline sample was a
`4.53 µs` host outlier). Point-trace medians were `2 505.4 → 2 474.6 µs`
polarized and `1 515.1 → 1 490.5 µs` scalar, unchanged within code-placement
noise.

O1 (`8e350b39`), 366-hit point-hit Stokes deposit in `Eyebox::accumulate`,
three runs of 12 before/after pairs on a machine with other work holding the
CPU near 100 % (`RAYON_NUM_THREADS=1`, pinned to logical CPU 31 at high
priority; absolute times about 1.5× earlier reports and spread wide): paired
after/before `0.70`, `0.69`, `0.74` (`0.696`, `0.685`, `0.740` in the table).
One quieter run of a near-identical build gave `6.267 → 4.072 µs` against the
`3.92 µs` target. The ratios are the usable figure; the `3.92 µs` target is not
confirmed by those runs. The quiet repeat below settles it. The scalar control
read 0.990–1.141 in the loaded runs and typically 0–5 % slower across runs; the
polygon deposit (7 beams) was unchanged within noise. Cloud-in-cell has no
speedup, the gain depends on run length, and a trace whose consecutive hits
always change direction or bin was tested for correctness but not timed. See
[O1 Stokes report](o1-stokes-report.md).

Quiet repeat on 2026-12-24 with the release code (`e04dbd42`), same protocol,
no other process busy: medians of the three runs `6.135`, `6.091`, `6.145` µs
before and `4.013`, `4.038`, `4.023` µs after, paired `0.656`, `0.660`,
`0.660`. The deposit is within 3 % of the `3.916 µs` it cost before the frame
fix. The scalar control read `0.981–0.985` and the polygon deposit
`0.993–0.995`, so the slowdown seen under load was noise.

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| Summing hit-basis Stokes in the eyebox | the two-ray probe gave `(1, 0, 0, 0)` instead of `(1, −1, 0, 0)`; Python S1 deficit `0.000237369886` | all mixed-angle Stokes maps | replaced by transport to detector x/y before summing | `audit §5`; `acb5f6b` |
| Fixed detector-plane field projection as the on-axis model | favours one transverse polarization at oblique incidence and needs a detector response model | wrong for the wide-angle eyebox | power-preserving shortest-rotation model kept as the default; projecting response is opt-in D1 (implemented for polarized point hits, §5.30) | `reweight-stokes-report` "Detector Stokes"; plan §D1 |
| Per-hit field re-projection | complex dot product and rescaling division for every hit | the deposit cost that `b12f53d` still paid | replaced by cached 2×2 rotation of the incidence Stokes; old path test-only oracle | `stokes-rotation-report` |
| Broad near-normal skip instead of exact `+z` | would change S1–S3 | result drift near normal | only exact `+z` skips; exact `−z` applies the handedness sign only | assessment "Candidates"; `stokes-rotation-report` |
| Keeping the audit's `\|S1\| ≤ S0` assertion as the final fix | valid inequality, but cancellation came from mixed bases | hid the real frame error | restored `S1 = -S0` to round-off in Python | `audit §5`; `acb5f6b` |
| 256 seeds for S1–S3 in the 40-facet weight-window check | S2 read `2.99 SE` at the original incidence readout, `3.04` in the detector frame over the same 256 seeds | too close to the 3 SE gate | 512 seeds for S1–S3; scalar and S0 keep 256 | `reweight-stokes-report` |
| O1 in the polygon deposit | it already projects once per beam and each beam meets a bin once; 7 beams, time within noise of `cell_map` | none | not changed | [O1 Stokes report](o1-stokes-report.md) |

### 5.29 Which method when

The plan's rule, with the numbers this document records behind it. "Planar"
means a plate or facet array whose surfaces the beam tracer accepts.

| Situation | Method | Evidence |
|---|---|---|
| Planar plate or facet array, any efficiency or uniformity target | the deterministic tree, or M1 beams where the scene is plane and the source is a grid | 14.0 / 1.6 / 2.4 ms to 1 % against 15.7 / 54.9 / 13.0 ms for the best stochastic row; M1 1048.8× over roulette on the 2-D plate |
| Polarized, and many runs share one control map | M2 shared-path CV | 149.8×/279.3× variance at 0.952× per-ray time; 29.5× wall clock once the control build is amortised |
| A target tighter than about 0.05 %, or a tree that explodes | M3 + M2 | 39× lower variance per ray than M2 alone; M3 alone beats EyeboxAware 6.9–7.6× at 0.2 % |
| One run, a loose target, no control map | M2 alone, or the default look-ahead | M2 alone is fastest in wall clock at 1 % and 0.2 % (52.6 ms against 72.0 ms) |
| Curved or freeform plate, or a finite-distance source | L3 tubes on a deterministic trace, or the roulette path; never M1 | M1 refuses both by name (`0c3a228`) |
| A deep tree with no analysis target | eyebox-aware look-ahead over the plain draw | 0.028× the plain draw's time at equal error on the deep plate; 1/78 on the 2-D expander (§4.1) |
| A source grid behind the trace, any scene | `RayTubes` (with `compute_uncertainty` for a peak) | 0.53 % RMS at 397 rays, 0.0185 % against a 1e-5-ray binning, a bore at exactly 0.000 %; the L2 uncertainty closes 86.7–99.9 % of the peak gap (§4.2, §5.11) |
| A stochastic trace under your control — roulette, Sobol, M3 — and no source topology | `DifferentialEstimator` through `Tracer::with_differentials` | 0.0884 % RMS against tubes on the singlet, 0.0000 % against M1 on the plane, 96.0 / 94.0 % CI coverage, for 1.13–1.29× the trace (§5.15) |
| A scattered hit list, imported points, unequal weights, or no tracer to change | `AdaptiveKde` — `Abramson` for weighted or fast, `Knn` for unweighted point clouds, `ProgressiveKde` for streaming passes | 2.1–2.7× better peak than a fixed bandwidth, 13.8–24.1 ms at 10⁵ hits, and always a peak lower bound (§5.16) |
| A sharp bore or aperture edge, and no source grid | tubes if the grid exists, otherwise differentials; **not** a KDE | 43–57 % bore leakage for a KDE against 0.000 % for tubes and 0.49 % mean for differentials (§5.16) |
| A quick reference, or more than about 10 hits per cell | `Binning` (`CloudInCell` or `Nearest`) | 1.30 ms at 10⁵ hits and 13.57 ms at 10⁶, with no bandwidth assumption (§5.16) |
| A colour map of a planar scene the beam tracer accepts | `BeamTracer::trace_spectral_xyz` at 64 `EqualPower` wavelengths | `0.0123` ΔE00 in `1.68 ms` on the coated cascade and `1.4214` in `6.82 ms` on the dispersive plate, against `13.06` at 16 λ (§5.19) |
| A chromatic map of a scene the beam tracer refuses — curved, freeform, a finite source, a roulette survivor — with smooth colour | hero sampling, `HeroDensity::Color` and `DispersionPolicy::Split` | `9.32×` equal-time per-cell ΔE00 FoM on the coated cascade, `8.12×` on the dispersive N-BK7 cascade and `3.77×` on the dispersive-entry prism; `Terminate` reads `0.31×` and `0.66×` (§5.18) |
| A colour step or aperture edge in a stochastic map | `Binning` with `Nearest` | `0.0058` ΔE00 with the edge on a cell wall and `0.0628` mid-cell — the only spatially unbiased estimator — where CIC adds `2.10` on a wall (§5.19) |
| A smooth stochastic colour map with more than about 10 hits per cell | `CloudInCell`, or the shared-bandwidth `KDE (Abramson)` where the colour is a continuous dispersive gradient | CIC 2.4–2.8× below Nearest on RMS error (`0.1400` against `0.3866`, and `0.0237` against `0.0628` mid-cell); Abramson `1.8245` against `2.0489` and `4.8684` on the plate, but `1.58–4.72` ΔE00 of blur at a step (§5.19) |
| Which importance density a hero trace draws from | `Color { observer }` = `S·(x̄ + ȳ + z̄)` for chromaticity, `Photometry` = `S·V` for luminance, `Radiometry` = `S` for UV or IR flux, `Response` for a camera or filter, `VisibleFallback` when the source is not known | the product density is `1.39×` of the coated cascade's `9.32×` and the four-wavelength rotation the other `6.71×`; `Color` samples only where `x̄ + ȳ + z̄ > 0` (360–830 nm), so a UV or IR budget needs `Radiometry` (§5.18) |
| Nothing about colour: a monochromatic trace | the default loops; hero is a separate module in its own CGU | `trace.rs` 0 lines changed; the off path reads `+1.82 %` scalar and `−1.05 %` polarized over 15 single-thread pairs, ranges overlapping (§5.18) |
| One geometry, many coating or region-efficiency designs | trace once and re-weight: `ScalarReweightTable` for power or scalar work, `PolarizedReweightTable` when the source is polarized, `SpectralPolarizedReweightTable` when the answer is colour | the trace is the expensive part — `29.4 ms` to build against `0.0051 ms` (scalar) and `0.0858 ms` (polarized) per design on the 40-facet array, exact to `< 1e-12` (§5.20) |
| A result the re-weighting table can be read from | a signature-preserving trace: `MergePolicy::Signature` (the default of `trace_scalar_reweight`), `Auto { preserve_signature: true }`, or `None` — never a default `Auto` result | a merged arrangement has no per-piece `PathSignature`, so a default result cannot be re-weighted at all (§4.19) |
| Which table: scalar, polarized or spectral | scalar when only power or an efficiency map is asked for; polarized whenever the source has a polarization (the trace is unpolarized so both channels survive, then `C' = J C J†`); spectral when the answer is colour and the scene may disperse | `< 1e-12` against a full retrace on all three; 2×2 coherency `3.04–3.19×` faster than 4×4 Mueller; a non-dispersive scene shares one trace across 64 λ for `0.7097 ms` (§5.20) |
| A design whose `culled_power_bound` exceeds your tolerance | retrace: the bound is a bound, not an estimate | it covered the cutoff-0 difference on every design tested at `1e-4` and `1e-6`, and the optimisation example retraces its optimum for exactly this reason (§5.20) |
| A `max_depth` that cuts the guided beam | retrace, or raise `max_depth` until the guided beam exits or meets the end wall — the bound is loose there by construction | `0.90` reported at a depth cut where only `7.6e-6` reaches the eyebox; from `max_depth = 64` the bound is back on the `energy_cutoff` ghost tail (§5.20, `report §6`) |
| A prism, a roof, or a pentaprism | a convex solid of plane facets (`Polyhedron`, `roof.rs`) — not a row stack, and not an extruded section | a folded path has no row order and a ridge cannot live in an extrusion; the pentaprism's deviation is exactly `R(90°)` and the roof erects the image (§5.21) |
| A reflecting face that polishing cannot turn | `WallBehaviour::Mirror` for an ideal reflector, or `WallBehaviour::Coated` with a real stack where a partial mirror is wanted | 22.5° is far below the critical angle, so a polished face passes the beam; an uncoated ideal mirror books no loss and is not a design variable (§5.21) |
| A roof's polarization or image quality | the 3-D field oracle in `tests/support/oracle.rs` as the reference, and P1/P2 before any image budget is claimed | a loss/DOP test passes for a field with the wrong phase; an uncoated roof retards 139° per face and leaves a linear image at `S₃/S₀ = 0.352` (§5.21, `report §4`) |
| A colour map in the viewer | chroma-only ΔE00 by default (the white matched to each cell's Y), full ΔE00 when brightness is the question; `Nearest` at a step, CIC or the shared-bandwidth KDE on a gradient | `48.7` full against `3.89` chroma-only on the same cascade; `0.0058` against `0.0628` for Nearest on a wall and mid-cell (§4.18, §5.22) |
| Above about 250 surfaces of many small facets, or a profile that puts `Bvh` at the top | opt-in `ObvhsBroadPhase` behind the default-off `obvhs` feature; never a threshold in surface count alone | 1.2–1.4× faster than `Bvh` above ~250 surfaces, half the memory (`77` against 136–149 B/surface), but 3.2× slower on the 43-surface 40-mirror cascade; crossover ~200–250 surfaces, ceiling ~1.3× (§5.23) |
| A facet, cascade mirror, slab face or coated rim whose stack is not symmetric | state the side the stack is written from with `CoatingSide` / `coat_top` / `coat_bottom` / `WallBehaviour::Coated { side }`; never flip the geometry | front is local `−z`; the back sees films reversed; `Front` returns the same `Arc` and is bit-identical to before; `R` differs by `0.030–0.048` on the asymmetric fixture while power `T` agrees to `1.2e-15` (§5.25) |
| Launching a beam through an in-coupling prism | `IncouplingPrism::at_face(..)` + `FacetArray::attach`, with `GuidedBeam::Momentum` or `Angle`; one refractive interface that replaces the wall or fills an open edge and keeps its id | plate front / prism back; a 1.40 design momentum arrives at `1.3999999999999997` over five launch rays; a tilted launch that cannot cross into the plate is refused by name (§5.25, §5.26) |
| A scalar or spectral re-weight table whose delivered paths meet one event key at more than one incidence angle | incidence-aware scalar table: defaults per cos θ and side, overrides still broadcast per `EventKey`, conflicting delivered queries refused by name, `FACET_SCALAR_DEPTH = 14` | depth 10–14 exact: scalar cell errors `1.73e-18` (None) and `3.64e-17` (Signature), spectral XYZ `2.60e-18`; compact table evaluation `0.47–0.76×` baseline, bytes reduced `17–26 %`, build `1.03–1.21×` and bytes `1.05–1.25×` against `d5b98f6` (§5.27) |
| Polarization summed at a detector or eyebox | transport each hit to the detector x/y frame before summing: cached 2×2 rotation of the incidence Stokes with the handedness sign; exact `+z` skips it | two y-polarized beams give `(1, −1, 0, 0)`; Malus law to `1e-14`; S0 byte-identical; rotation matches field projection to `1.14e-15` on `6,144` hits; deposit `6.1348 µs` per 366 hits against `8.1448` before (§5.28) |
| Coherent or partially coherent detection, or a projecting sensor | D2 adds opt-in detector-cell Jones summation and Gaussian partial coherence to polarized, unmerged M1. D1 adds an opt-in projecting sensor for polarized point hits on a plain, planar absorbing detector with one fixed normal; `CoherenceDetector::with_sensor` applies it before the coherent sum. Both have Python bindings. | Incoherent deposit is bit-identical, two-path visibility matches the analytic 0.8, and pupil-expander interference modulation is 0.741096 for the laser and below `4e-16` for the LED. D1 normal-incidence parity, oblique closed form and mosaic recovery pass to `1e-13`, and the thin-film sensor matches the Airy formula to `1e-9`. See [D2 coherence report](d2-coherence-report.md) and [D1 sensor report](d1-sensor-report.md). |

### 5.30 Projecting sensor response (D1)

The opt-in projecting sensor in `crates/taffeta-waveguide/src/sensor.rs`
(commit `e4712419`) keeps only the in-plane field at a polarized point hit,
applies an optional interface response, obliquity factor and plane-fixed
analyzer, and records the Stokes vector in front of the analyzer plus a closing
power ledger. The bare sensor reads `|E_s|² + cos²θ |E_p|²` and books the axial
`sin²θ |E_p|²` as projected away. With a response the projected field is the
refracted field inside the sensor: the p factor is `T_p cos²θ₂`, not
`T_p cos²θ`. The geometric cosine is already in the map because hits carry
power and an oblique beam covers a larger footprint; `Obliquity::Cosine` is an
additional pixel acceptance. All numbers below are from the
[D1 sensor report](d1-sensor-report.md), which records 11 passing sensor tests.

Limits: polarized point hits on a plain absorbing detector. Since
[curved sensors](curved-sensor-report.md) it may be any smooth built-in shape, read in
the tangent plane at each hit, with true cell areas. Coherent sums still need a flat
detector. Polygon beams and
coherent sums go through `CoherenceDetector::with_sensor` (§5.34). Python has both since 2026-12-24. For 100 000 hits
it takes 21.0 ms bare, against 14.5 ms for the Stokes eyebox, and 497 ms with a film on a
30° cone, where every new angle is solved ([F7](f7-measurements-report.md)).
`EntranceLut` replaces the solve with a table. At 128 angle intervals and 2 nm the maps
differ by at most 4.1e-5 of the incident power. Its run time is not measured yet. The
sensor evaluates its own optional interface response, with wavelength a caller
argument. Mosaic recovery assumes one Stokes vector and uniform illumination
across the tile, with no demosaicing or response inversion; recovered Stokes
vectors describe the in-plane field. Absorbing sensor media use the normalized
complex refracted p axis, checked against independent complex Fresnel equations
to `1e-12` (`tests/sensor_absorbing.rs`). Microlenses, crosstalk,
quantum efficiency and noise are not modelled. `SensorMap` adds powers only.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Normal-incidence parity with the rotation eyebox, cell by cell: 4 states, tilted detector, both `SubBin` modes | agrees | 1e-13 | `crates/taffeta-waveguide/tests/sensor.rs::normal_incidence_equals_the_rotation_eyebox` | `e4712419` |
| Oblique closed form for Stokes vector, signal and ledger: 5° to 80°, 4 azimuths, 3 obliquity settings | agrees | 1e-13 | `…/sensor.rs::oblique_projection_and_obliquity_match_the_closed_form` | `e4712419` |
| Malus's law with a plane-fixed analyzer at 50° | agrees | 1e-13 | `…/sensor.rs::a_plane_fixed_analyzer_follows_malus_at_oblique_incidence` | `e4712419` |
| Partially polarized Stokes recovery from 6-channel, 4-channel and co-located pixels, and the in-plane state at 40° | recovers | 1e-13 | `…/sensor.rs::a_polarimetric_pixel_recovers_a_known_stokes_input` | `e4712419` |
| Bare sensor interface against Fresnel (n = 1.5 and 4) and Brewster's angle | agrees | 1e-12 | `…/sensor.rs::a_bare_sensor_interface_matches_textbook_fresnel` | `e4712419` |
| `NavetteCoating` film on n = 4 against the Airy formula, to 70° | agrees | 1e-9 | `…/sensor.rs::a_thin_film_sensor_matches_the_airy_formula` | `e4712419` |
| Index-matched interface equals the bare projection, from both sides | agrees | 1e-12 | `…/sensor.rs::an_index_matched_interface_is_the_bare_projection` | `e4712419` |
| Hits of opposite phase add as powers; orthogonal states add to unpolarized | agrees | 1e-13 | `…/sensor.rs::hits_add_as_powers_whatever_their_phase` | `e4712419` |
| Waveguide regression, debug build | 352 passed, 0 failed, 52 ignored (ignored tests not run) | — | `cargo test -p taffeta-waveguide` | `e4712419` |

#### Benchmarks

No throughput measurement was taken (D1 report §4).

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| Polygon beams, coherent sums and curved sensors | `SensorMap` takes only polarized point hits on a plain planar absorber | polygon beams and coherent sums need the coherent detector | beams and coherent sums done in `CoherenceDetector::with_sensor` (§5.34); curved sensors done for `SensorMap`, not for coherent sums ([report](curved-sensor-report.md)) | [D1 sensor report](d1-sensor-report.md) §4, §5 |
| Mosaic demosaicing and response inversion | not implemented; recovery assumes one Stokes vector and uniform illumination across the tile | polarimetric recovery is limited to a uniformly lit tile, and recovered Stokes describes the in-plane field | documented limit | [D1 sensor report](d1-sensor-report.md) §4 |
| Absorbing sensor media | normalized complex refracted p axis; tested since 2026-12-24 for `4.15 + 0.044i` and `0.6 + 3i`, 0–80° | worst error `1.1e-15` | verified | [small-items report](followup-small-items-report.md) b |
| Throughput | 1.2–1.5 times the Stokes eyebox when bare; 28 times with a film at mixed angles | about 5 µs a hit for the film | measured 2026-12-24; a `CoatingLut` as the response should help and is not timed | [F7 benches](f7-measurements-report.md); [Python detectors](f6-python-detectors-coatings-report.md) |

### 5.31 ISO 10110 tolerancing (T1–T4)

`taffeta::tolerance` reads the ISO 10110 numbers of a Format 1 component or
assembly, builds random versions of the system, and reports percentiles and
yield with confidence intervals (commit `209e160e`; T1 engine hooks in the
[T1 perturbation report](t1-perturbation-report.md)). All T2–T4 numbers below
are from the [T2–T4 tolerancing report](t2-t4-tolerancing-report.md). Report §1
gives single-error changes against Optiland matching to `1e-13 mm`, and to
`2.8e-9 mm` for a tilt of the stop surface; the stop-tilt difference has no
confirmed line-level explanation. The report's proposed test table keeps 12
cases and 3 metrics at `1e-11 mm`.

Since 2026-12-25 mounting errors of parts and groups, cement wedge and bond thickness
are sampled too ([report](mounting-tolerances-report.md)). A triplet and a doublet agree
with Optiland to `5.1e-14 mm`. With example mounting values the Cooke yield falls from
0.782 to 0.281, and the decenter of a lens becomes the largest contributor.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| T1 zero perturbation and finite-difference slopes | zero perturbation bit-identical; centre-thickness slope `1.298427620977e-3` and front-radius slope `3.409398846577e-2` match directly built systems | bit for bit; derivative at `h = 1e-5 mm` | `zero_perturbation_is_bit_identical_to_nominal`, `a_single_perturbation_matches_a_finite_difference_sensitivity` | [T1 report](t1-perturbation-report.md) §3.1, §3.3 |
| Cooke single-error changes against Optiland | 12 cases, 3 metrics | 1e-11 mm | `single_errors_change_the_triplet_as_optiland_says` | `209e160e` |
| Form PV and RMS over D against the callout | within 0.15 % for B and C, 0.8 % for A | 0.5 %, 0.8 % | `form_errors_have_the_height_the_callout_states` | `209e160e` |
| Monte Carlo spread against RSS at 10 % | 1.6 % at 512 trials | 10 % | `small_tolerances_add_up_as_the_sensitivities_predict` | `209e160e` |
| Cooke yield, 256 trials | `0.730 [0.673, 0.781]` | interval | `the_cooke_yield_carries_an_interval` | `209e160e` |
| Form B / Form C PV over D | 273.032 nm for a 273.035 nm callout; 136.511 nm for 136.518 nm | — | report §4 | `209e160e` |
| Form A PV over D, R = 100 mm, D = 20 mm | 825.29 nm for 819.11 nm (`+0.75 %`) | — | report §4 | `209e160e` |
| Monte Carlo percentiles against independent Optiland run | nine percentiles agree within their 95 % intervals | 95 % intervals | report §4 | `209e160e` |
| Cooke yield, 4096 trials, best axial wavefront focus, illustrative limits | `0.778 [0.765, 0.790]`; standard error from scrambles `0.0044` | interval | report §5 | `209e160e` |
| First-surface centering defect in T1 | spot change for 1′ tilt wrong by up to `3.5e-6 mm` on a `9.5e-5 mm` change; fixed with `ResolvedSystem::object_frame` | — | `an_error_on_the_first_surface_does_not_move_the_object` | `209e160e` |
| Sobol against pseudo-random trials | meets the twofold trial-count target at 15 dimensions; variance ratios `1.4–5.1` at 27 and 39 dimensions with about 25 % relative uncertainty; past 32 dimensions the 32 strongest use Sobol and the rest pseudo-random | — | report §5 | `209e160e` |

#### Benchmarks

Two wavefront metrics per trial with the paraxial compensator, one thread:
`133 µs` per trial without irregularity and `755 µs` with irregularity on all
six surfaces. On all 32 threads the irregularity run makes about `10,600`
trials per second with the paraxial compensator and `710` with the best-focus
search. See the [T2–T4 tolerancing report](t2-t4-tolerancing-report.md) §5.

The statistical figures above were repeated after pseudo-random points got their
own seed domain (`4974c6a3`); the old ones are in the
[small-items report](followup-small-items-report.md).

**From Python.** The model, its options and results are bound since `b840d093`.
11,265 floats equal the Rust ones bit for bit (`tests/test_tolerance.py`). See the
[T5 report](t5-python-tolerancing-report.md).

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| Form-A power convention: parabolic height against exact axial sag | the plan's `Δc = 8·ΔPV/D²` is a parabola's height; axial sag is larger than the callout by `0.75 %` at R = 100, D = 20 mm and by `11 %` on the triplet's last surface (R = 16.4, D = 12 mm); Optiland uses exact axial sag there, and an interferometer measures along the normal | on steep surfaces the two conventions differ materially | parabolic rule kept for 0.2.x (decided 2026-12-24); a rule along the normal is studied as T8 | [T2–T4 report](t2-t4-tolerancing-report.md) §6 |
| Unsupported or report-only callouts: wavefront and slope callouts, lot variation, ISO 10110-11 defaults | no sampled mapping; each gives a `ToleranceFinding` | they are reported rather than silently dropped | documented limit | [T2–T4 report](t2-t4-tolerancing-report.md) §2, §6 |
| Datums, test areas and geometry limits | a datum with its own centering callout is held nominal with a finding and Format 1 has no seating-face datum; test areas other than one centred circle leave form unsampled; a thickness that moves a surface sideways is unsampled; shapes without a single curvature (biconic, toroidal, roof, axicon, Fresnel) take no radius or power tolerance | limits of placement, form and datum sampling | documented limit | [T2–T4 report](t2-t4-tolerancing-report.md) §6; [T1 report](t1-perturbation-report.md) §2.2 |
| Paraxial refocus with form errors | paraxial refocus is insensitive to irregularity | defocus compensation hides form error | use `BackFocus::Best` when form errors matter | [T2–T4 report](t2-t4-tolerancing-report.md) §6 |
| Yield and percentile interval assumptions | Wilson yield and pooled order-statistic intervals assume independent trials; for scrambled Sobol runs these are nominal reference intervals; yield also reports standard error across independent scrambles | intervals are nominal for Sobol | documented limit | [T2–T4 report](t2-t4-tolerancing-report.md) §6 |
| Vignetting in a metric | a metric uses surviving rays; `Measured::transmitted` gives the smallest share, but a drop does not fail a build by itself | low transmission is reported, not automatically failed | documented limit | [T2–T4 report](t2-t4-tolerancing-report.md) §6 |
| First version's hexapolar pupil | the outer ring lay on the stop's rim and all 36 rays were blocked | a small error could jump a metric | all builds use the same 128 pupil points off the stop rim | [T2–T4 report](t2-t4-tolerancing-report.md) §2 |

### 5.32 Second-order ghost analysis (A7)

`taffeta_seq::analysis::ghost` (commit `310ac61c`) screens second-order ghosts
and traces the top k, plus every ghost with an internal focus, on the image,
each refracting surface after the first reflection, and the internal-focus
plane. It is opt-in; no existing trace or analysis path changed. All numbers
below are from the [ghost analysis report](ghost-analysis-report.md).

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Paraxial foci against real rays near the axis | all 3 doublet and 15 triplet ghosts; error at 0.02 mm ray height ≤ `5.3e-8` (doublet) and `1.0e-4` (triplet) of the defocus, falling as h² | `5.3e-8` / `1.0e-4` of defocus | report Outcome table | `310ac61c` |
| Known doublet ghost against references | thin closed form to `1e-11`, thick hand-derived conjugates to `1e-11`, non-sequential trace to `1e-10 mm` and `1e-12` in power | `1e-11` / `1e-10 mm` / `1e-12` | report Outcome | `310ac61c` |
| Real-ray energy equals the coating product | all 15 triplet ghosts to `1e-12` | `1e-12` | report Outcome | `310ac61c` |
| Focus inside an element is flagged | found at `9.302 mm`, paraxial `9.310 mm` | — | report Outcome | `310ac61c` |
| 10-surface screen, 45 ghosts | `22.3 µs` median (three runs: `15.0`, `22.3`, `26.0`) | `< 1 ms` | report Outcome | `310ac61c` |

#### Benchmarks

Bare Fresnel surfaces, resolve and launcher included: 45 ghosts on 10 surfaces
screen in `22.3 µs` median (medians of three runs: `15.0`, `22.3`, `26.0`),
against the 1 ms target. A coated lens adds `N + N(N−1)/2` coating queries,
which is `55` for ten surfaces. On a quiet machine on 2026-12-24 the screen took
`9.0 µs` bare, `251 µs` with a film solved each time and `11.1 µs` with its cache. See the
[ghost analysis report](ghost-analysis-report.md).

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| Published doublet reference | the one paper found lacks the prescription, so it could not be checked; Optiland agrees on all 18 ghosts of a doublet and a triplet, to 2.1e-11 mm and 3.1e-13 in polarized power | reference rests on hand-derived conjugates, the non-sequential engine and Optiland | accepted; no published doublet number | [ghost analysis report](ghost-analysis-report.md) §"Incomplete or not covered" |
| Fourth order | opt-in with `GhostOptions::fourth_order_top_k`; the doublet's eight agree with Optiland to 3.8e-12 mm and 2.5e-13 in polarized power | matters where surfaces reflect strongly | done 2026-12-25; sixth order and above not built | [ghost analysis report](ghost-analysis-report.md) |
| Polarized reflectance | `GhostOptions::polarization` carries the field through every coating; the default is the mean of s and p at every surface | matters for a polarized laser at steep incidence | done 2026-12-25; the on-axis screen keeps the mean | [ghost analysis report](ghost-analysis-report.md) |
| Mirrors, gratings, tilts, thin lenses, gradient media | `RouteAnalysis`: 350 routes with light in five systems match the non-sequential engine to 5e-15 in power and 6e-13 mm; eight mirror ghosts match Optiland to 4.1e-12 and 3.0e-13 | `GhostAnalysis` still refuses these systems and names the new analysis | done 2026-12-25; not timed; surfaces that both transmit and reflect as intended (pancake lenses, beam splitters) are refused | [ghost analysis report](ghost-analysis-report.md) |
| Field, pupil and intensity limits | the paraxial screen is on-axis and `GhostOptions::field` moves real rays only; the default launch fills the nominal entrance pupil, and `beam_radius_mm` adds the light around it that the stop blocks on the direct path; the ray-tube peak is grid dependent and capped by a diffraction estimate; the damage finding is a concentration flag with no material threshold | findings are places to check, not damage verdicts | documented limit | [ghost analysis report](ghost-analysis-report.md); [follow-up register](implementation-0.2.0-worker-followups.md) §A7 |
| Python binding | `GhostAnalysis`, `GhostScreen`, `GhostOptions` and `ghost_system` | 1580 floats equal Rust's | done 2026-12-24 | [Python ghosts](f6-python-ghosts-assemblies-report.md) |

### 5.33 Compound prisms and shared-face assemblies (P3)

The air-spaced Schmidt–Pechan and Abbe–König prescriptions were checked against
an independent ray oracle at the helium d line (`587.5618 nm`) in the
[P3 oracle report](p3-oracle-report.md) (commit `c6166862`); `AssemblyBuilder`
(commit `767dbfef`, merged at `14c503c2`) provides the shared-face builder. The
Abbe–König fixture uses two ideal mirrors in its first part. All numbers below
are from the [P3 oracle report](p3-oracle-report.md) except the builder
migration trace count, which comes from the
[follow-up register](implementation-0.2.0-worker-followups.md) §P3.

#### Reference values

| Quantity | Value | Tolerance | Test | Commit |
|---|---|---|---|---|
| Schmidt–Pechan max point / direction / OPL / power error | `1.41e-13 mm` / `1.24e-15` / `2.84e-14 mm` / `6.66e-16` | scalar and two orthogonal polarized ledgers close within `1e-12` | `p3_oracle` | `c6166862` |
| Abbe–König max point / direction / OPL / power error | `1.87e-13 mm` / `1.14e-15` / `5.68e-14 mm` / `6.66e-16` | same | `p3_oracle` | `c6166862` |
| Axial glass path, Schmidt–Pechan / Abbe–König | `67.9244023768` / `144.8969696197 mm` (Abbe–König corrected from `127.9264068712 mm`) | — | `p3_oracle` | `c6166862` |
| 1 mm air gap between index-1.5 media | transmits `0.4886543006` at 1° and `0.2694711977` at 0.25° below the `41.81031490°` critical angle; matches the analytic incoherent sum over internal round trips | — | report §Joints | `c6166862` |
| Both 8 × 8 pupils | all 64 samples transmit; lag-two MTF sagittal/tangential `0.750000000/0.739833999` for Schmidt–Pechan and `0.750000000/0.601083490` for Abbe–König | — | report §Joints | `c6166862` |
| Shared-face builder migration | cemented Amici and 50:50 and polarizing cubes use the builder; byte-identical before/after scene dumps and 120 traced rays per fixture | — | [follow-up register](implementation-0.2.0-worker-followups.md) §P3 | `767dbfef` |

#### Benchmarks

No runtime benchmark is reported beyond the oracle checks and the 120-ray
migration parity.

#### Rejected or missed

| What was tried | Result | Impact | Decision | Source |
|---|---|---|---|---|
| Builder scope | caller-positioned convex prisms and polyhedra with declared, full matching faces; placement, partial-face or concave joints, global collision and undeclared-contact detection, and a finite-thickness cement layer as a joint are outside it; Python has the builder since 2026-12-24; a thin film can represent cement optically, and the oracle's separate finite equal-index-layer control does not add a builder feature | builder covers the named convex assemblies only | documented limit | [follow-up register](implementation-0.2.0-worker-followups.md) §P3; [P3 report](p3-oracle-report.md) |
| Oracle scope | named prescriptions at `587.5618 nm`; 24 primary rays spanning three transverse positions, both roof orders, two roof offsets per half, axial and tilted input; one pupil grid per fixture; a geometric 1 mm air-gap control | does not establish coherent tunneling across the air gap | accepted for the named fixtures | [P3 report](p3-oracle-report.md); [follow-up register](implementation-0.2.0-worker-followups.md) §P3 |
| Air-spaced erector migration | the two air-spaced erectors still use their earlier merge path; their oracle passes are evidence for their prescriptions | not yet moved onto `AssemblyBuilder` | open follow-up | [follow-up register](implementation-0.2.0-worker-followups.md) §P3 |
| P4 general concave solids | vertices plus face loops, non-convex planar polygons, manifold checks and signed-volume orientation are not built | no concave part has been needed | on demand | [follow-up register](implementation-0.2.0-worker-followups.md) §"Related planned work"; plan §P4 |

### 5.34 Coherent detector: exact crossing beams and projecting sensor

Errors are relative to the incoherent energy of the cell. All numbers are from the
[coherent detector report](coherent-detector-report.md).

| Quantity | Value | Tolerance | Commit |
|---|---|---|---|
| Incremental deposit against a full recompute | `3.1e-14` | `1e-12` | `176028ee` |
| Beams kept with `accumulate_complete_group` | 0 | — | `176028ee` |
| Two crossing beams against the analytic cell average, `1e-7` to 100 fringes per cell | `1.4e-13` | `1e-12` | `39e21b15` |
| Total energy against cell size | `2.1e-14` | `1e-12` | `39e21b15` |
| p fringe contrast against crossing angle, with the sensor | `9.7e-15` | — | `a86abb48` |
| Sensor power ledger | `2.2e-16` | `1e-12` | `a86abb48` |

Before `39e21b15` the phase was read once per overlap. For crossing beams with
about a fringe or more per cell that was wrong by up to 1.4 times the incoherent
energy. Parallel beams, including the pupil expander, were not affected.

On a quiet machine the deposit is 70 times faster at 128 source points, 8.6 times at
16 and about equal at one. A sensor adds nothing measurable. Partial coherence costs
17 times the coherent sum at 100 fringes per cell ([F7](f7-measurements-report.md)).

## 6. Open targets

Open points that are not targets are in the [list of open items](open-items.md).

Targets from the plan that are not met, with the best measured value so far and
what would move them.

| Target | Set by | Best measured so far | Status | What would move it |
|---|---|---|---|---|
| Seq polarized/scalar ≤ 1.35× on a Fresnel-only design | B2 runtime SIMD | Cooke field-only packet was 0.98× the unpolarized packet time and 0.10× the scalar polarized time. With the operator, the ratios were 1.42× and 0.15×. | **met for field-only tracing** | Separate operator and navette cases are in the [B2 SIMD report](b2-simd-report.md). |
| M1b ≥ 100× over roulette with < 0.1 % error on the facet arrays | M1 (2026-12-13) | 31.1–39.2× (8-facet, `Auto`), 31.1× (40-facet, `Auto`), 1741× on plates; unmerged M1 gave 12.5× | **met on plates only** | M1c is built (`a754dce`) and does not move this row: it makes the evaluation after one trace cheap, not the trace. A merging scheme that tolerates incommensurate ghost shifts would; M2/M3 carry the stochastic residue (39× lower variance per ray when stacked, though the deterministic tree is still faster at 1 %) |
| Tube-map estimate ≤ 10 % of trace time | L1 validation targets | 10.0 % at 32 threads (parallel raster, L2), 15.6 % single-threaded; 25.4 % with the uncertainty estimate; in the waveguide L3 reads 7.07 % at 32 threads and 1.93 % at 1 on a 64×64 map | **met at 32 threads (sequential and waveguide), open single-threaded and with uncertainty** | the remaining cost is the raster and the 6×6 LDLᵀ fit per vertex; a fused per-cell kernel would be the next step |
| Roulette ≥ 10× faster than deterministic at 1 % RMS | Phase F/G, restated by H2 | 1.4× (G2); deterministic still wins on the facet arrays (14.8 ms against 26.1 ms) | **abandoned with a criterion**: needs N ≥ 7.9e5 hits per ray at a 1 % target, where the best measured plate offers 1.15e5 | a real design that needs it; otherwise not worth chasing |
| M1c: a full uniformity and efficiency evaluation < 1 ms per design | M1c design | landed as `a754dce`: `0.0051 ms` scalar `[0.0050..0.0054]` and `0.0858 ms` polarized at `1e-4` (`0.4691 ms` at `1e-6`) on the 40-facet array, exact to `< 1e-12` for 6 states × 3 designs, with `culled_power_bound` on every evaluation | **met**, on both tables | nothing on the target; P1/P2 are what consume it next, and a re-weightable default `Auto` result stays a merge-policy choice |
| L3 waveguide tube maps: what is still missing | L1–L5 order | built and validated on three planar benches (1e-9 interior against M1), one curved plate with a point source (95.31 % CI coverage), sheets, folds and thread independence; the plan's "tube meshing ≤ 10 % of trace" reads 7.07 % | **met for the deterministic waveguide case** | a second curved/freeform bench, scattering and rough surfaces, and the stochastic case (L4) |
| L4 ray differentials, L5 adaptive KDE, Python bindings for the light-level and M series | L1–L5 | landed as `11c9f60` and `e69cf62`: L4 0.0884 % RMS against tubes, 0.0000 % against M1 on the plane, 96.0 / 94.0 % CI coverage; L5 2.1–2.7× better peak than one global bandwidth; 111 pytest and 152 exported names | **all three met** | nothing for the L-series itself; the three rows below are what it leaves behind |
| A differential for every direction-changing `Transmitted` interaction | L4 review | `ThinLens` is exact (`< 1e-9` on `dp` against whole-ray differences, plus the closed-form focus); every other deflector is refused with `valid = false` and counted in `invalid_rays` / `invalid_energy` | **open by design, and correct as it stands** | the transport for each new interaction as it lands; until then the refusal is the answer, not a gap to be filled by passing the old differential through |
| A KDE on a sharp edge | L5 | 43.3 % peak / 26.7 % mean bore leakage (Abramson) and 57.0 / 46.0 % (k-NN), against 0.000 % for tubes and 0.49 % mean for differentials | **open, and not closable inside a KDE** | source topology (tubes) where a grid exists, or a footprint the ray carries (§4.14); a KDE that also took a footprint would be the differential estimator with a bandwidth on top |
| Curved and aspheric L4 benches | 0.2.0 Wave 2 | Curved-plate RMS error against RayTubes was 0.2434%. Sequential even-asphere RMS error against RayTubes was 1.8228%, with a direct finite-difference error of `2.099e-9`. | **measured** | [C1 coverage report](c1-coverage-report.md) |
| M2 control variates ≥ 10× variance reduction; M3 weight windows ≥ 3× fewer rays | M2/M3 | M2 149.8×/279.3× on the polarized H2 array at 0.952× per-ray time (1.47× wall clock to 0.2 % RMS including the M1 build, 29.5× excluding); M3 3.97× / >18.7× / 5.91× on 40 facets / 2-D facets / 2-D plate; M3+M2 39× lower variance per ray than M2 alone | **both met, with a wall-clock caveat** | the caveat is the build: M2 alone beats M3+M2 in wall clock at 1 % and 0.2 % (52.6 ms against 72.0 ms); M3+M2 wins below about 0.05 % |
| Watch: bias on the 2-D plate under M3 | 0.2.0 Wave 2 | At 4096 seeds, scalar and S0 were 1.26 SE and the highest component was S1 at 1.61 SE. | **within the 3 SE gate** | Keep the 256-seed regression and rerun the higher-seed gate when M3 changes. See [C1 coverage report](c1-coverage-report.md). |
| Colour per eyebox cell: XYZ through the CIE observers, then u′v′ and ΔE00 maps | plan §"Colour metrics through `taffeta-color`" | landed as `5980505` on top of the hero source (`092b8c5`): per-cell XYZ in W × CMF (lux or cd/m² with a `PhotometricCalibration`), xy, u′v′, McCamy CCT with a validity flag, Δu′v′ and ΔE00 against four whites, luminance uniformity, the display summaries, and 95 % intervals that cover a 10⁷-ray reference in `93.41–94.78 %` | **met** | the four rows below are what it leaves open |
| The multi-line spectral source with hero wavelengths | plan §"After Phase K: multi-line spectral source and hero wavelengths" | landed as `092b8c5`: five line shapes on an inverse-CDF domain, the `0.05 nm` lines resolved to `<1e-6`, four wavelengths per bundle, and `9.32×` equal-time per-cell ΔE00 on the coated cascade (`8.12×` dispersive, `3.77×` on a prism) | **met**, with the three corrections in §7 items 23–25 | C1 measured `N = 2, 4, 8`. Near-critical-angle variance under `Terminate` remains open (§5.18). |
| L4 ray differentials on a hero trace | 0.2.0 Wave 2 | Scalar and polarized traces carry per-companion footprints. Monochromatic parity was within `1e-12`; dispersive Split parity against independent wavelength traces was within `1e-9`. | **implemented** | The eyebox uses the footprints for a radiometric irradiance map. See [C1 coverage report](c1-coverage-report.md). |
| A shared-bandwidth colour KDE on a sharp colour or aperture edge | the colour review | `1.58–4.72` ΔE00 RMS of smoothing bias across the coated/uncoated step, against `0.0237` for CIC mid-cell and `0.0058` for Nearest on a wall | **open, and not closable inside a KDE** | `Nearest` or `CloudInCell` when a step is present, M1 when the scene is planar; the shared bandwidth cannot fix it, because the smoothing that removes the false chroma is the same smoothing that blurs the step |
| `HeroDensity::Color` and `Photometry` ignore UV and IR | hero report §8 | the density samples only where `x̄ + ȳ + z̄ > 0` or `V(λ) > 0` (360–830 nm); that is the whole `7.90 %` raw radiant-energy difference against the beam tracer on D65, and `ȳ = 0` there, so no colour is wrong — but a UV or IR flux budget is short | **open, by design** | `HeroDensity::Radiometry` (`S` alone) for a radiometric budget; a product density over the full source support is the alternative, and it needs a detector response that reaches there |
| Order-statistic confidence intervals need `B ≥ 8` batches | colour report §6 | the delete-one jackknife is asymptotically exact for smooth means and noisy on `max`, `p95` and `fraction_under_jnd` when a cell sits on the JND threshold; the coverage study ran `B = 16` | **open, with a stated floor** | more batches, or a per-metric estimator for the three order statistics |
| M4's deferred dependencies | plan §M4 | `obvhs` 0.4.0 is now in the tree behind the default-off `obvhs` feature and measured (`602e3b1`, §5.23): 1.2–1.4× over `Bvh` above ~250 surfaces and half the memory, but 3.2× slower on the 43-surface cascade, so `Bvh` stays the default | **superseded:** the tree of this workspace, `WideBvh`, is the default from six surfaces up ([report](wide-bvh-report.md)) | a per-scene-shape trigger (not size alone) and a hybrid distance-ordered wide walk; `kiddo` (L5, `e69cf62`) and `spade` are already in the tree |
| `obvhs` above ~250 surfaces as a default broad phase | `602e3b1`, report §9 | feature `obvhs` off and `Bvh` default; 1.2–1.4× faster above ~250 surfaces, half memory, 3.2× slower on the 43-surface cascade; hybrid walk and `x86-64-v3` not measured | **superseded** by `WideBvh`; `obvhs` stays an opt-in experiment | a per-scene-shape selector, a hybrid walk (wide node test, children popped by entry distance), then `target-cpu=x86-64-v3` |
| Incidence-aware scalar table's build cost and retained bytes | `acb5f6b`, `b12f53d` | against `d5b98f6`: build 1.03–1.21× and bytes 1.05–1.25× after optimization; evaluation is 0.68–0.96× | **open overhead, accepted for exactness** | a cheaper representation of the exact per-incidence history; coarser keys and delayed promotion were rejected for exactness (§5.27) |
| Detector Stokes deposit cost, O1 | 0.2.0 Wave 3 | Consecutive hits sharing a direction and a bin are summed in the incidence basis and rotated once in `Eyebox::accumulate` (`SubBin::Nearest`). Energy and `S0` are bit-identical; `S1`–`S3` agree with the per-hit path to `4.9e-17` of `S0`. Paired after/before `0.70`, `0.69`, `0.74` over three runs on a loaded machine; `6.27 → 4.07 µs` per 366 hits in one quieter run. | **done** | Quiet repeat of the release code on 2026-12-24: `6.135 → 4.023 µs` per 366 hits, paired `0.656`, `0.660`, `0.660`, within 3 % of `3.916 µs` (§5.28). Gain depends on run length, cloud-in-cell has no speedup, and hits that change direction or bin every time have not been timed. See [O1 Stokes report](o1-stokes-report.md). |
| D1 projecting sensor response, D2 coherent and partially coherent detection | 0.2.0 Waves 1 and 3 | D2 coherently sums M1 footprints with matching wavelength, source point and polarization tags; fringe visibility, average energy and both Gaussian coherence limits passed. D1 adds an opt-in `ProjectingSensor` for polarized point hits on a plain, planar absorbing detector with one fixed normal. `CoherenceDetector::with_sensor` projects each beam before the sum, and crossing beams are integrated exactly (§5.34). | **D1 and D2 implemented**, with Python bindings | `SensorMap` also reads curved detectors; coherent sums on them are not supported ([curved sensor report](curved-sensor-report.md)). D1 evaluates its own optional interface response, with wavelength a caller argument. See [D1 sensor report](d1-sensor-report.md) and [D2 coherence report](d2-coherence-report.md). |
| Manufacturing tolerances (T1–T6) | 0.2.0 Waves 2 and 3, 0.2.x F8 | T1 landed material, sag, local break/return and sequential perturbation hooks. T2–T4 add the Format 1 tolerance model, random builds, yields and confidence intervals: Cooke single-error changes match Optiland to `1e-13 mm` (`2.8e-9 mm` for stop tilt), nine Monte Carlo percentiles agree within their 95 % intervals, the 10 % Monte Carlo spread agrees with RSS within `0.5 %`, and Sobol meets the twofold trial target at 15 dimensions (`1.4–5.1` variance ratios at 27 and 39 dimensions). T5 binds it in Python, bit-identical to Rust. T6 finds a budget from limits and a yield: a Cooke budget for 90 % has `0.9199` (`0.9017–0.9350`), and `0.9102–0.9375` with 16 other seeds, in `3.96 s` on 32 threads. | **T1–T6 implemented; T7b drawing sheets open** | The `77.8 %` Cooke yield (`76.5–79.0 %` nominal interval) uses illustrative limits and best axial wavefront focus. Form A uses the plan's parabolic height rule `Δc = 8·ΔPV/D²`, which differs from exact axial sag by `0.75 %` at R = 100, D = 20 mm and up to `11 %` on the steep Cooke surface; the parabolic rule is kept for 0.2.x. See [T1 report](t1-perturbation-report.md) [T2–T4 report](t2-t4-tolerancing-report.md) and [T6 report](t6-inverse-tolerancing-report.md). |
| Ghost analysis, `taffeta-export` (GLB), ISO 10110 drawing sheet (T7b) | 2026-12-13 plan notes | Ghost analysis landed for second-order, rotationally symmetric refracting paths with mean s/p reflectance: 45 ghosts on 10 surfaces screened in `22.3 µs` median; doublet hand-derived conjugates agree to `1e-11`, the non-sequential trace to `1e-10 mm` and `1e-12` in power; an internal focus is flagged at `9.302 mm` against paraxial `9.310 mm`. `taffeta-export` writes GLB, glTF, SVG, DXF, PNG, PDF and STL: the Khronos validator reports no error and no warning, arc radii equal the prescription to `3.0e-10 mm` (rounding allows `5e-10`), meshes stay within `4.15e-3 mm` at a tolerance of `0.01 mm`, and 1,960 of 1,974 library lenses export. T7b is not started; T7a (the Format 1 gaps) is done, and the multi-line spectral source with hero wavelengths landed as `092b8c5`. | **ghost analysis implemented for second and, opt-in, fourth order, also through mirrors and gratings; export implemented, with STEP; T7b not started** | The fast screen is for rotationally symmetric lenses. Mirrors, gratings, folds and tilted parts go through the route analysis. Sixth order and above and surfaces that both transmit and reflect are outside both. Python bindings landed on 2026-12-24. Fourth order, polarized light, light outside the pupil and the Optiland comparison followed on 2026-12-25. No published doublet number was reproduced. A coated screen takes 251 µs, or 11.1 µs with the film cache. See [ghost analysis report](ghost-analysis-report.md) and [export report](a8-export-report.md). |
| Laser gain models G1–G4 | deferred stage | in both tracers, with pulses, ghosts, Format 1 scenarios and Python | **implemented**, not timed | [laser gain report](laser-gain-report.md) |
| Publish the Python wheel to PyPI | owner's decision | nothing published; no token in the workflow | **owner's call** | — |
| G2's 10× verdict: which deterministic row to charge against | G2 report asks the plan to record it | charged against the deterministic run at the coarsest cutoff within 1 % RMS of the converged map (`1e-7`, 73.7 ms), because the draw also stops at 1 % RMS. Against the converged row (`2e-9`, 310 610 hits/ray, 204 ms, 0.029 %) it would be 2.6× | **missed by 7×** (the draw is 1.4× faster) | settled 2026-12-24, [small-items report](followup-small-items-report.md) e |
| `PupilSampling` alias for `PupilPattern` | K4 review nit | C2 removed the Rust alias and migrated its caller. Python already exposed `PupilPattern`. | **closed in 0.2.0 C2** | [C2 cleanup report](c2-cleanup-report.md) |
| Runtime AVX2 packet dispatch in the baseline build | 0.2.0 Wave 2 | Four-lane SIMD dispatched once per bundle on CPUs meeting pulp’s V3 feature check. The Cooke bundle ran 4.80× faster than the forced-scalar Rust path. Runtime AVX2 was 1.41× faster than the portable SIMD fallback. | **implemented** | Cross-dispatch agreement within `1e-12`. The installed Windows wheel measured 5.24× between its packet-backed spot and scalar trace APIs on the same rays. See the [B2 SIMD report](b2-simd-report.md). |
| Display colour through the viewer (the spectral colour dashboard) | plan §"Display colour through navette" | landed as `a272d66`: D65, LED-triplet and laser-triplet sources, the source spectrum, the true-colour eyebox image with exposure, Δu′v′/ΔE00/luminance/CCT heatmaps with JND contours, the u′v′ diagram with a white-centred inset, and the summary with 95 % intervals; hero runs on the background executor and can be cancelled; chroma-only ΔE00 reads `3.89` against `48.7` for the full value | **met**, with the review folded in | the captures' frame cadence is a two-interval sample, and the plan's own section is not marked done — `viewer/taffeta-viewer/colour-report.md` is the record |
| Roof prisms and the pentaprism | plan §"Roof prisms and the pentaprism" | landed as `2bd2ae7`: the pentaprism's exact `R(90°)` deviation (`≤ 2.9e-16`), the Amici's half turn by two TIRs at 60°, `det +1` against `−1`, the ridge's `n·√2·sin(2ε)` to `6.5e-8`, watertight convex solids, and the 3-D field oracle at `1.2e-15`; two ideal-mirror defects fixed on the way (`42c5261`, `707f6e6`) | **met** | the five rows below; ridge-edge diffraction and a P-coating stack bound to a roof face stay out of scope as stated |
| P1: the roof's pupil split and the ridge's width | plan §"After the roof prisms" (added 2026-12-14) | the Amici primary paths give `S₃/S₀ = 0.352472110744` for the +45° input. The bare tangential MTF is 0.601083 versus 0.750000 ideal at lag 16 of 63, and 0.600454 with a 20 µm ridge. The split-pupil and strip diffraction cuts match the analytic forms. | **validated on the Amici** | use the same MTF metric for P2 coating recovery. [P1 prism pupil report](p1-jones-pupil-report.md) |
| P2: phase-correcting roof coatings, and real mirror coatings (opt-in) | plan §"After the roof prisms" | the [TIR gate](p2-tir-gate-report.md) passed. The [Amici stack](p2-amici-coating-report.md) recovers tangential MTF from 0.601083 to 0.750000. The [dispersive pentaprism design](p2-pentaprism-design-report.md) recovers it from 0.456225 to 0.750000 at 532 nm. The separate reflector gives 97.6911% for silver and 87.8996% for aluminum at 22.5°. | **validated** | [P2 metal reflector report](p2-metal-reflector-report.md) |
| P3: compound prisms, convex parts cemented or air-spaced | plan section P3 | The air-spaced Schmidt-Pechan and Abbe-Koenig pass independent path, joint energy, and Jones-pupil checks for the named prescriptions at 587.5618 nm. The Abbe-Koenig glass path was corrected to 144.8969696197 mm. Equal-index cement and critical-angle fixtures pass. | **validated** | The reusable shared-face builder is used by the direct-vision Amici and both beamsplitter cubes. Their surfaces and 120 ray traces per fixture matched the previous builders byte for byte. The two air-spaced erectors still use their earlier merge path, and the oracle does not establish coherent tunneling across the air gap. See [P3 oracle report](p3-oracle-report.md) and [builder documentation](../crates/taffeta-waveguide/src/assembly.rs). |
| P4: general (concave) solids | plan §"After the roof prisms" | not started, and deliberately last: vertices plus face loops, non-convex planar polygons, manifold checks and a signed-volume orientation test | **open, waiting for a need** | a real part that needs a step or a groove; every classical prism and every roof is convex |
| Sequential dispersing-wedge presets reusing `PrismSection` vertices | prism-builder deferral, 2026-12-14 | designed only: the section carries the geometry and no scene, so a sequential builder can take the same vertices and derive its coordinate breaks from them instead of defining each prism twice | **not started** | a sequential element refracts through each surface in row order, so an internal TIR and the bounces a classical prism is defined by have no row to go in — a complement to §4.13's solid, not a replacement |

For context on the suite itself: the last whole-tree count with a number in it is
the roof branch's gate at `2bd2ae7` — `cargo test --workspace` over 106 test
binaries, 1 189 tests, 0 failed, with `clippy -D warnings`, rustdoc `-D warnings`,
`cargo check -p taffeta-py`, `fmt --check`, the abi3 wheel, 129 pytest,
`mypy --strict` clean on 18 files and 188/188 API names. Before that, the prism
builder's gate at `ceb5945` on its branch read 1 112 passed, 0 failed, 66 ignored,
and 105 pytest on the rebuilt wheel. The L4 and L5 reviews both ran
the whole workspace suite (`cargo test --workspace`, `clippy -D warnings`,
rustdoc `-D warnings`, `cargo check -p taffeta-py`, `fmt --check`) after their
own changes and quote no count; the Python side reads 111 pytest at `e69cf62`.
The hero and colour branches pass the same five gates and also quote no count —
115 pytest at `092b8c5` and 118 at `5980505` are the only numbers they state.
Earlier revisions of this document measured 1 079 passed, 0 failed, 58 ignored
across 92 test binaries at `af2044c` with `cargo test --release --workspace`
(raw output not kept). The M1c branch's own count is not quoted; §7 lists
the per-stream counts. The 2026-12-17 work raised the count: the coating-side
gate at `bd4f01d` read 1 226 passed, 0 failed, 79 ignored with 137 pytest; the
audit at `d5b98f6` read 1 227 passed; `acb5f6b` 1 231 passed, 79 ignored;
`b12f53d` 1 231 passed, 80 ignored; `736a146` 1 232 passed, 80 ignored; and the
viewer's own workspace passed 38 tests at `b07b717`.

## 7. Where the sources disagree, and what could not be read

Two sources that disagree are both shown, with an explanation where one exists.

1. **M1's speed-up over roulette.** 535.5× (2-D plate, M1 report and commit
   `404b4d6`), 1048.8× (my run of the same test at `af2044c`, `MergePolicy::None`),
   1741× (M1b `Auto`, `af2044c`). Three things differ at once: the merge policy
   in effect, the machine, and the parallelism. The beam tracer is
   single-threaded while the roulette baseline runs over rays with rayon, so a
   loaded machine depresses the *beam* time relatively more and *raises* the
   ratio — yet the worker's ratio is the *lower* one, and its absolute beam
   times are 2× mine (1.17 ms against 0.51 ms on the plate, 119 ms against
   76 ms at 40 facets) while its roulette times are similar (628 ms against
   540 ms). The likeliest reading is a slower single-threaded beam path on the
   shared machine. **Use the ratio only with its absolute times**, as the table
   in §5.4 does.
2. **The slab fast path.** 2.39× (M1 report) against 1.71–1.75× (my run). Both
   are the same test; the difference is measurement, not code, and it moves in
   the opposite direction to row 1, which is what suggests noise rather than a
   consistent machine effect.
3. **The J1b polarized ratio has three values.** Commit `e69c51f` says 1.30×
   the scalar packet (1.12× PGO+v3) and 0.22× the full scalar polarized tracer;
   the worker's completion message says 1.16× and 0.85× packet scalar on a
   shared machine (0.29× and 0.18× scalar polarized); the J1b review says 1.73×
   default and 1.46× PGO+v3 for the *explicit-Fresnel* Cooke, with both packet
   modes on the same lane Fresnel path. The review is the fair comparison — it
   removed the path asymmetry that made the earlier ratios flattering — and it
   is the one the open target refers to.
4. **Seq polarized/scalar across sessions.** 1.40× (Phase G), 1.45× (E/D),
   1.46× (Phase H). The Phase H review ran an interleaved A/B against
   `e63f13f` (six pairs) and found no change at all: polarized 45.1–47.9 ms
   before against 45.9–47.8 ms after, scalar unchanged. The 1.40× was a quieter
   session, not a faster build. Both numbers are shown in §5.2 and §5.3.
5. **The LUT lookup baseline.** The plan's scorecard quotes "190–300 ns
   (load) / 153 ns (quiet)" against 94.1 ns after W12, but W12 re-measured
   `9e8af25` itself and found 150–171 ns for identical code and an identical
   test. So the 190–300 ns was a loaded machine, not a regression, and the
   "130 ns of section 3" is not reproducible at any commit. The 94.1 → 105.7 ns
   spread of the reported numbers is session noise around ~100 ns.
6. **L1's cost share.** 27.7 % (L1 report), 28 % (commit `77bed0a`), 27.1 %
   (L2's re-measure of the L1 state), 27 % (plan). All the same measurement to
   rounding, against different trace baselines (9.241 ms in L1, 8.388 ms in L2).
7. **M1b at 40 facets.** 0.7× of unmerged (M1b report, `Geometry` policy) against
   0.57× (follow-up and my run, `Auto`). Different policies, not different
   measurements; both are in §5.4 and §4.3.
8. **H2's "2.8× faster than deterministic".** Withdrawn by H2b: the same
   request costs 1 400 rays, 56 batches and 26.1 ms at a measured 0.549 %, not
   the 5.2 ms that was extrapolated from a lucky one-batch error. The plan
   records the withdrawal; this document does not use the 2.8×.
9. **K3's first calibration.** Round 1 reported Sobol calibration up to 1.25;
   the K3 review showed the excess was the finite 32 768/16 384-ray reference
   (SE 0.14 % / 0.12 %) plus B = 4 scatter, and re-measured against a 262 144-ray
   leave-one-seed-out reference as 0.830–1.224. The round-1 figures are
   superseded; §5.3 quotes the second. The sweep was repeated on 2026-12-25 with
   separate `Pseudo` seeds: 0.857–1.159.
10. **Test counts differ by source.** 894 (I2–I5), 908 (J1a), 910 (J3), 972
    (K1/K2), 976 (K4), 990 (K3), 998 (K5), 1033 (baseline at M1), 1046 (M1),
    1047 (L1), 1059 (L2), 1077 (M1b), 1078 (M1b follow-up), 1079 (my run at
    `af2044c`), 1085 (L3), 1094 (M2), 1095 (M2 follow-up), 1101 (M3). These are
    not contradictions: most gates were run with one workstream's diff applied
    alone, so each count is "the suite plus that diff". Only the `af2044c`
    number and the `1e3dcee` number are whole-tree runs. The Python counts move
    the same way, branch by branch: 115 pytest and 163 stub names at `092b8c5`,
    118 and 171 at `5980505`.
11. **M2's variance ratios have two generations.** 133.8×/150.5× efficiency and
    30.8×/53.8× map RMS in the first report, at 0.934× per-ray time;
    149.8×/279.3× and 43.1×/206.5× after the drift guard, at 0.952×. Commit
    `03b6244` quotes the second. The second is authoritative: the first CV loop
    consumed RNG in a different order from the polarized loop, which the
    bit-for-bit guard caught, and the plan records the catch. §5.12 keeps both
    rows so the change is visible.
12. **L3's curved-plate coverage: 93.8 % or 95.31 %?** Both, on different error
    bars. 20 batches with z = 1.96 (df = 19) cover 93.5 % by construction and
    measured 93.8 %; 100 batches of 10⁵ rays with a t quantile measured 2 196 of
    2 304 = 95.31 % (94.92 % on z). The 95.31 % is authoritative and is what the
    test asserts; 93.8 % describes the confidence interval, not the map.
13. **L3's path-key cost: +2.42 % / +3.59 %, or −0.49 % / −0.12 %?** Before and
    after the `is_regional` skip, not two measurements of one build. The commit
    message quotes the after figures and the follow-up report quotes both;
    §4.10 and §5.11 show the pair.
14. **M3's ">18.7×" is a lower bound on a race J3 lost.** J3 stopped at the
    100 000-ray ceiling on the 2-D facet efficiency target with 0 of 3 seeds
    met, so the ratio is at least 99 989/5 350 = 18.69×. The uniformity row is
    not bounded that way (J3 met it at 61 248 rays) and reads 119.6×, which the
    commit rounds to 120×. The two figures in the commit are different metrics,
    not the same one measured twice.
15. **M3's ray-count ratios depend on which importance source.** The commit's
    3.97× is the beam adjoint; the guide-adjoint row for the same scene is
    3.42×. Both pass the ≥ 3× target, and §5.13 names the source on every row.
16. **M2's 1.47× is not comparable with the 0.2 % rows in §5.13.** The M2 report
    states 1.47× faster to 0.2 % RMS including the M1 build, but does not
    tabulate the baseline; the M3 acceptance table's EyeboxAware row at 0.2 %
    is 756.4 ms, against 52.5 ms for M2 alone, which cannot be a 1.47×. The two
    stop at different ray counts (37 952 against 512) and measure different
    actual RMS. Both are reported as their sources state them; this document
    does not divide one by the other.

17. **The `Frame` bug's scope.** The worker report behind `d268281` says
    "anything facing −z (`looking_along(p, -z)`) was affected". It was not.
    `is_unrotated` mis-read only frames built from an *exact* matrix:
    `Frame::looking_along(p, −z)` builds its half turn with
    `from_axis_angle(x, π)`, which stores `(1, 0, 0, 6.1e-17)`, so the w slot is
    not exactly zero and the check answered correctly. Verified against nalgebra
    0.33.3. On `main` the only exposed caller was `FacetSpec::frame`
    (`crates/taffeta-waveguide/src/plate.rs`), and only with a facet normal
    exactly −z and an in-plane axis exactly +x; the prism's −z end is an exact
    half turn by construction and is what took the wrong answer.

18. **L5's "the peak does not converge" was a measurement, not the method.**
    The branch's first table ran one seed to 64 passes, and `map.peak()` there
    is the maximum over cells, which at a single pass is an order statistic with
    a long positive tail. The review re-ran 128 seeds × 1 024 passes: the true
    peak bias reads −1.97 % ± 0.08 % against −1.93 % predicted from
    `bias₁ · mean(s_p²)`, and `map.peak()` reads −1.93 % ± 0.08 %. Both tables
    are in §5.16; the 64-pass reading describes the estimator's noise, not its
    bias.
19. **Hachisuka et al. 2008 against Knaus and Zwicker 2011.** The branch's first
    message cited Hachisuka et al. for the whole method. They are two halves:
    the radius schedule `s_{p+1}² = s_p² (p + α)/(p + 1)` is Hachisuka's, and
    the probabilistic average-of-passes argument — the one that makes
    `bias₁ · mean(s_p²)` a prediction — is Knaus and Zwicker's. `e69cf62` cites
    both. The old citation is right for the schedule and wrong for the
    convergence claim.
20. **L4's first "no regression" compared differentials-on with
    differentials-off, not the branch with `main`.** Read that way the feature
    looked free, because the differential was not in the trace unless asked for.
    The review asked for an interleaved A/B of two compiled harness binaries —
    `main` `c021995` against the rebased branch — and the layout alone turned
    out to cost +6–13 % with the feature off. §5.15 carries that table; the
    lesson is the one M2 and L3 already taught: the comparison has to be the one
    a user gets, with the feature idle.
21. **The −17.5 % in that A/B is not a gain.** One row of eight — waveguide H2
    40-facet, roulette scalar, 4 096 rays, 3.986 ms `[3.801..4.372]` → 3.288 ms
    `[3.145..3.354]` — moves by more than the other seven together, and nothing
    in the change touches that path except where the code lives. Five of the
    eight moved at all, in both directions (−6.6 … +3.2 %). It is recorded as
    measured and **not claimed as a speed-up**; a rerun on an idle machine is
    what would settle it.
22. **L5's flat-top binning row was first measured on cells the beam never
    fills.** At `dx = 0.1 mm` the 0.5 mm ray spacing leaves 96 % of the cells
    empty, so that row measured under-sampling, not the estimator. The row in
    §5.16 is the re-run on the L2 `1.6 mm` bore grid — edge radius 3.3045 mm,
    edge error 0.3955 mm, 2.480 % peak and 1.653 % mean leakage — and only the
    continuous estimators are quoted on the `0.1 mm` grid.

23. **Hero's "beats uniform by >256× samples" against the fair six-way table.**
    The H report compares the Sobol hero sampler against a *pseudo-random*
    uniform baseline. That comparison is real, and the pseudo-random curves are
    where the figure comes from, but it measures the QMC generator as much as
    the sampler. The six-way table in §5.18 separates the two: against the
    Sobol uniform baseline a solver would ship beside it, hero needs `3–4×`
    fewer samples, and `~2×` fewer than single-λ with the same product density;
    `~59×` stands only against pseudo-random (`~31×` of it the four-wavelength
    rotation, `~1.9×` the density). The worker report copied into §8 still
    carries the first claim, which is why it is kept as data and the numbers
    above are the corrected ones.
24. **`13.17×` against `9.32×`.** Two different quantities, both reported as
    the variance figure. The first version's `delta_e00_rms` was
    `|ΔE00(est, white) − ΔE00(ref, white)|` — a difference of two colour
    differences to the same white, which is not an error between the estimate
    and the reference and has no reason to behave like one. With
    `XyzMap::delta_e2000_against` in its place the equal-time FoM falls from
    `13.17×` to `9.32×`, and the decomposition is quoted with it: `1.39×` from
    the product density and `6.71×` from the rotation. The completion message
    still reads `13.17×`; the crate report, the commit body and §5.18 carry the
    corrected pair.
25. **The dispersive case was not measured at first, and it changes the
    recommendation.** On a non-dispersive cascade `Terminate` looks like a
    reasonable economy. On the N-BK7 cascade it reads `0.31×` and on the
    dispersive-entry prism `0.66×` against independent per-ray λ — worse than
    not using hero sampling at all, for colour. The policy follows: `Split` is
    the default for colour, `Terminate` for flux. The first report would have
    supported the opposite recommendation by omission rather than by error.
26. **The off-path A/B: `+10 %`, then `+4.4 %` / `+7.6 %`, then `+1.82 %` /
    `−1.05 %`.** The first A/B read `+10 %` scalar on the expansion plate. The
    committed table reads `+4.42 %` scalar and `+7.63 %` polarized at 32 threads
    on a 43 ms test with 25–28 % jitter, and `+1.82 %` / `−1.05 %` over 15
    single-threaded pairs, whose ranges overlap. All three are in §5.18, none of
    them is a regression, and the 15-pair single-threaded rows are what the
    verdict rests on; the polarized single-threaded row is faster, which is not
    claimed either.
27. **Nearest's `0.0054` ΔE00 against `0.106`.** Same estimator, two grid
    alignments. At `16 × 4` the colour step lands on a cell wall and the Sobol
    points align with the power-of-two cells, so the binned error collapses; at
    `15 × 4` the step bisects a cell and Nearest reads `0.1061`, which is the
    realistic Monte Carlo floor. The commit states both (`5980505`: "0.106 on
    15 columns is the realistic figure") and §5.19 keeps both rows. The `16 × 4`
    row is a best case, not an error: it is what a power-of-two grid plus Sobol
    stratification gives when the step falls on a wall. The same review that
    produced it also removed a
    reference of Nearest against itself, which is §3.8's row and not a
    disagreement between sources.
28. **CIC's "2.4–3.3×" names a variance ratio in the prose and an RMS ratio in
    the tables.** The report's takeaway says CIC "cuts variance by 2.4–3.3×",
    and the commit body repeats it, but the same report's tables carry RMS
    errors: `0.3866 → 0.1400` on the cascade (`2.76×` on RMS, `7.6×` on
    variance), `4.8684 → 2.0489` on the plate (`2.38×`, `5.7×`), and
    `0.0628 → 0.0237` mid-cell (`2.65×`, `7.0×`). Neither quantity is
    `2.4–3.3×` over those three pairs. §4.17 and §5.19 quote the RMS ratios,
    which are the ones the tables support, and say which quantity they are.

29. **M1c's first-version speeds against the landed ones.** The completion
    message quotes `0.0037 ms` scalar, `0.0618` / `0.1322 ms` polarized at
    `1e-4` / `1e-6`, and `0.54` / `1.11 ms` spectral at 16 / 64 λ; the landed
    table reads `0.0051`, `0.0858` / `0.4691`, `0.3600` / `0.7097` (`a754dce`,
    §5.20), each the median of 15 release runs. The difference is the code the
    review added, not a re-measurement of one binary: the cut leaves cost the
    scalar and polarized rows (`0.0037 → 0.0051`, `0.0618 → 0.0858`), and the
    reusable workspace saved the spectral ones (`0.54 → 0.3600` and
    `1.11 → 0.7097`). Quote the landed table; the first set is why §5.20's
    ablation table exists.
30. **M1c's exactness was pinned on one scene and its speed measured on
    another.** The first report proved `< 1e-12` on the 8-facet array and quoted
    `0.0618 ms` on the 40-facet array, and the completion message says "across
    8-facet array and 40-mirror cascade", which is true and is not the scene the
    timing is about. The landed tree pins the 40-facet array as well (§5.20).
    A scope disagreement between a claim and its evidence, closed in review.
31. **The viewer colour timings: `728 ms` and `0.10 ms`, or `869 ms` and
    `0.17 ms`?** The completion message says the cascade's first D65 map took
    728 ms from preset load with 0.10 ms of mean CPU render time;
    `viewer/taffeta-viewer/colour-report.md`'s capture table reads 869 ms and
    0.17 ms for the D65 cascade, and 0.10 ms is the RGB-laser row's render mean
    (791 ms load). Both pairs come from the same dispatch. The report is the
    later, inspected record and §5.22 quotes it; the completion message's pair
    reads like two rows taken across.
32. **Full ΔE00 at `48.7` was not a wrong number, and chroma-only at `3.89` is
    not a smaller version of it.** The first dashboard compared every cell with
    the white at the scene's luminance, so a cascade spanning about 40× in Y
    made the full value a luminance map. §3.8 carries it as a defect because the
    default misread; the quantity itself is the engine's and stays available as
    the toggle.
33. **"The composite has no closed form" was a bookkeeping claim.** The roof
    report's first version said so and pinned per-face numbers plus an
    ellipticity bound. A field is a 3-vector and the rule that carries it
    through a hit is unambiguous in whatever pair the amplitudes were written,
    so the composite *is* a closed form in the field: the oracle now matches the
    traced exit field to `1.2e-15`. The retraction is the report's own (§5.21).
34. **`6nε` against `n·√2·sin(2ε)`.** A small-angle roof formula quoted
    second-hand was pinned as `√2/3` of the traced separation. The
    reconciliation does not hold arithmetically (`4√2 ≈ 5.657` against `6`), and
    the figure cannot state whether `ε` is the dihedral's or each face's, or
    which plane the split is measured in. The comparison is dropped; the derived
    closed form, which the trace follows to `6.5e-8` relative, is what the test
    asserts, and §5.21 keeps the printed ratios.
35. **The suspected TIR field bug was not a bug.** `PolarizedTraceResult::field`
    reports the last state the depth-first walk resolved, which in a branching
    scene need not be the delivered beam; a state whose last face is a TIR
    carries the *reflected* field, and the evanescent side enters only through
    the two Fresnel phases. The test pins that field to `1e-16` and the doc
    comment now says what "last resolved" means. The worker called it a quirk
    rather than a defect, and §5.21 records it as documented behaviour.
36. **The ideal-mirror defect was invisible to the test that covered it.**
    `branch_amplitudes` gave an uncoated `Reflect` branch Fresnel's window
    amplitudes. The existing core test used equal indices on both sides, where
    `r = 0` and a zero-power guard returns the ideal answer, so it passed; what
    found the defect was the 3-D oracle on a mirrored pentaprism face, where the
    mirror delivered `0.0199` of a `0.9578` beam. M1c's estimator carried the
    same guard. The roof review left it open on purpose and the coordinator sent
    it back (`707f6e6`); §5.20 and §5.21 both pin it now.
37. **The roof report and the plan entry were dated 2026-12-15 while the work
    landed on 2026-12-14.** Both were corrected at landing. §2's dates are
    commit dates, so the row is 2026-12-14.
38. **The plan's "Display colour through navette" section is still written as a
    plan although the dashboard landed.** `a272d66` delivers what it asks — ray
    colour through navette, spectrum colour, the gamut clip by desaturation —
    and adds the dashboard around it. The record is
    `viewer/taffeta-viewer/colour-report.md`; §6 marks the item met and says
    where the record lives. A gap in the sources, not a contradiction.
39. **The coupler media order moved every reflective facet-array number.** The
    interface had prism on the front / plate on the back since `d1f754b`, so a
    design momentum of 1.40 arrived at `1.3507252762758684` (50.56° against
    53.13°). `bd4f01d` swapped to plate front / prism back: `1.3999999999999997`
    over five launch rays. The film grade moved `20 → 50 nm` to `30 → 60 nm`,
    delivered `0.4970 → 0.5270`, and every old→new value is in §5.25; the old
    numbers in §2 row 31, §5.3 and §5.11 are kept as measured and flagged there.
40. **The wedge-launch validation was a second defect in the same interface.**
    §6 of the coating-side report fixed the media; the audit then showed that
    `launch` accepted tilts where the ray cannot cross into the plate. For equal
    indices, a 60° wedge and the 53.13° design, the old solver returned the
    guided ray unchanged with `g·a ≈ +0.1196`. `d5b98f6` validates the tilt and
    both crossing directions on every edge; §5.26 carries the check.
41. **The polarized H2 differential reference was aliased.** The 16 × 16 tensor
    grid read `0.146107`, 32² dipped to `0.127285`, 64² read `0.137028` and
    128² `0.137057`; the raw in-box sum dipped even with differential spreading
    bypassed, while all-detector energy barely moved. A fixed 16,384-point Sobol
    reference reads `0.135580` against the roulette's `0.137300 ± 0.001287`
    (`rel = 1.269 %`); the table is in §5.26 and the old §5.15 row keeps its
    note.
42. **The scalar table's "exact" claim stopped at depth 11 until incidence was
    keyed.** The old table stored the first weight it saw for each
    `(surface, region, branch)` and applied it at every incidence, so the
    eight-facet depth 12–14 cells were wrong by `1.70e-6`, `1.70e-6` and
    `2.42e-6` (one depth-12 beam reconstructed `5.203704853e-5` against traced
    `5.544423719e-5`). The report first cut the scalar test to depth 11; the
    audit called that avoiding a real error, and `acb5f6b` keyed the table on
    incidence cosine and side, restoring depth 14 with errors `1.73e-18` (None),
    `3.64e-17` (Signature) and `2.60e-18` (XYZ), and refusing genuinely
    conflicting delivered queries by name (§5.27).
43. **Detector Stokes had been summed in mixed bases.** The tracer records each
    hit's Stokes in that hit's incidence pair; normal and oblique hits label the
    same y field oppositely (`(0.5, −0.5, 0, 0)` against `(0.5, +0.5, 0, 0)`),
    so the old eyebox deposit gave `(1, 0, 0, 0)` where the detector-frame sum
    is `(1, −1, 0, 0)`. The audit loosened the Python assertion to
    `|S1| ≤ S0` (`0.000237369886` deficit at worst); `acb5f6b` carries each hit
    to detector x/y before summing and restores `S1 = -S0`, and `736a146`
    applies the cached 2×2 rotation instead of re-projecting the field (§5.28).
44. **"The old film grade is worse than doing nothing" was too broad.** The
    audit shows old `20 → 50 nm` min/max `0.314748` beats old flat-50
    `0.206266`; it loses on nine-point (`0.314748` against `0.502444`). The
    fixture claim is narrowed to worst-bin uniformity at equal mean film
    thickness; the audit's sweep and test are in §5.26.
45. **The optimization assessment's prose turns a ratio into a percentage
    reduction on 40 facets.** Its table gives Weights evaluation `0.467–0.517`
    on eight facets, `0.706–0.711` on 40 facets and `0.669–0.759` on the
    cascade, and the commit and recommendation quote `0.47–0.76×`. The prose
    says Weights "reduces evaluation by ... 70–73 % on 40 facets", but the
    `0.70–0.71×` ratio is a 29–30 % cut; its `47–53 %` on eight facets and
    `24–33 %` on the cascade match the table's reductions. §5.27 quotes the
    ratios from the table.
46. **The coating-side report's §3 table still reads `(front 1.70, back 1.75)`
    for the coupler interface.** Its §6 and the test compare plate front (1.75)
    and prism back (1.70), which is the final code; the §3 line predates the
    swap. §5.25 follows §6 and the test.

### What could not be read

- **`.references/`** (Opossum, optics-lab, the beam-tracing paper's code,
  colour-science) is git-ignored and is *not present* in this worktree. Every
  statement about those references here comes from the plan, the commits or a
  worker report, never from the sources.
- **`target/`** build artifacts in the other worktrees were skipped as
  instructed. There is no `target/criterion` directory anywhere, so no
  criterion benchmarks exist to import.
- **No machine-readable result files exist** beyond JSON Schema files and
  example documents: a search for `*.json`, `*.jsonl`, `*.csv`, `*.log`, `*.txt`
  across all nine worktrees found only `crates/taffeta-io/schemas/*.json`,
  `crates/taffeta-io/tests/data/*.json` and the licence texts. The benchmark
  tables live in prose, in the crate reports (`mile2-report.md` 216 kB,
  `MILESTONE.md` 193 kB) and in the worker reports.
- **The four worker worktrees were re-read for this revision** (`l3-waveguide-tubes`,
  `m2-control-variates`, `m3-adrrs`, `m1b-merge`): all four are clean — no
  untracked JSON, JSONL, CSV, log or note files, and no criterion output — so
  nothing was taken from them. `opticsWolf/l3-waveguide-tubes` and
  `opticsWolf/m1b-merge` hold pre-rebase copies of commits that are on `main`
  as `0c3a228` and `28d4585`; the M2 and M3 branches are at the commits on
  `main`, with no extra work.
- **This revision ran no bench and no test either.** Every number here is
  quoted from a worker report, a commit message, a crate report or the plan, or
  checked against the test source for its name and tolerance; nothing was
  re-measured. The two new subsections (§5.15, §5.16) take their tables from
  `docs/l4-differentials-report.md` and `docs/l5-kde-report.md`, which are on
  `main`, and every test name in them was checked against
  `crates/*/tests/*.rs` at `e69cf62`. The hero and colour revision ran no bench
  and no test either: §5.18 and §5.19 take their tables from
  `docs/hero-wavelengths-report.md` and `docs/colour-eyebox-report.md` on
  `main`, and every test name in them was checked against
  `crates/taffeta-core/src/sampling/{hero,spectral}.rs`,
  `crates/taffeta-waveguide/tests/{hero,colour_eyebox}.rs` and
  `crates/taffeta-py/tests/{test_hero,test_colour_eyebox}.py` at `5980505`.
- **`backup/pre-purge`** is a pre-rewrite snapshot of the 2026-12-10 work
  (73 commits that are not on `main`, 9 missing). Its commit subjects duplicate
  `main`'s under different hashes and it holds no results of its own; it was
  read for its log only.
- **`okfgraph.toml` and `literature/`** do not exist in this worktree, so there
  was nothing to leave alone and nothing to avoid committing.
- The two crate reports (216 kB and 193 kB) were read through their headline
  sections as quoted by the plan and the worker reports, not line by line; where
  this document quotes a section number (`§16.6`, `§19`, `§20`, `§21`, `§22`,
  `§23`) the number comes from the plan or a worker report that cites it.
- The J2/J2b report sections 20 and 21 exist only on `experiment/j2-rqmc`, so
  they were copied read-only into [`results-data/raw/j2-rqmc-report-sections-20-21.md`](results-data/raw/j2-rqmc-report-sections-20-21.md)
  rather than linked.
- The Python wheel was not rebuilt for the first version of this document; its
  pytest counts and the Python/Rust overhead ratios were quoted from the reports
  and the plan. The 2026-12-14 revision rebuilt it from the head of
  `opticsWolf/prism-py` and §5.8 carries that count, which was measured; the
  overhead ratios are still quoted.
- **This revision ran no bench and no test.** The M1c, roof and viewer numbers
  are quoted from `docs/m1c-reweighting-report.md`,
  `docs/roof-pentaprism-report.md`, `viewer/taffeta-viewer/colour-report.md`, the
  four commit bodies and the seven worker reports copied into §8, and every test
  name was checked against the source at `11f7ac2`:
  `crates/taffeta-waveguide/tests/{beam_reweight,pentaprism,roof_prism,roof_polarization,polarized}.rs`,
  `crates/taffeta-core/src/polarization/transfer.rs` and
  `viewer/taffeta-view/{src,tests}/colour.rs`. The viewer's numbers are its own
  workspace's quick-look captures, not engine benchmarks, and the M1c table's
  `[min..max]` ranges are the report's 15-run ablation, not a re-run here.
- **The 2026-12-20 amendment ran no bench and no test either.** Every number in
  §5.23–§5.28 is quoted from `docs/obvhs-broadphase-report.md`,
  `docs/coating-side-report.md`, `docs/coating-side-audit.md`,
  `docs/reweight-stokes-report.md`, `docs/reweight-perf-report.md`,
  `docs/reweight-optimize-assessment.md`, `docs/stokes-rotation-report.md`,
  `viewer/taffeta-viewer/refine-report.md`, the eight commit bodies and the plan
  entries for D1/D2 and the optional Stokes deposit, and every test name was
  checked against the source at `736a146`:
  `crates/taffeta-waveguide/tests/{obvhs,broad_phase,coating_side,coupler,facet_array,differentials,irradiance_tubes,beam_reweight,polarized,weight_window}.rs`,
  `crates/taffeta-waveguide/src/{cwbvh,plate,coupler,eyebox,beam/reweight}.rs`,
  `crates/taffeta-py/tests/{test_coating_side,test_facets,test_reweight,test_coatings}.py`
  and `viewer/taffeta-view/src/{camera,editing,hero,sources}.rs`. The raw-data
  files in `docs/results-data/` were not touched by this amendment (§8).
- One of the seven copied reports,
  [`2026-12-13_scope-expansion-all-branches-worker-reports-timeline-solutio_4236e4.md`](results-data/worker-reports/2026-12-13_scope-expansion-all-branches-worker-reports-timeline-solutio_4236e4.md),
  is not a worker's completion message: it is the owner's scope-expansion brief
  for the document's second version, kept for the record and cited for no
  number. The other six are the M1c, roof, roof-review, reweight-guard and
  viewer-colour pair.

## 8. Raw data

Everything in `docs/results-data/`:

| Path | What it is | Size |
|---|---|---|
| [`worker-reports/`](results-data/worker-reports/) | the 104 exported worker reports, one per task, oldest first by file name; thirteen of them arrived with the 2026-12-14 amendments (L3 ×2, M2 ×2, M3 ×2, the prism bindings, L4 ×2, L5 ×2, the hero source and the colour review) and seven more with this one (the M1c report, the reweight guard, the roof pair, the viewer-colour pair and the 2026-12-13 scope brief) | 104 files, 245 kB |
| [`raw/git-log-main.txt`](results-data/raw/git-log-main.txt) | `git log --format='%h %ad %s%n%b' --date=short main`, 93 commits with bodies | 66 kB |
| [`raw/git-log-branches.txt`](results-data/raw/git-log-branches.txt) | logs of `experiment/j2-rqmc`, `backup/pre-purge`, `viewer`, `opticsWolf/c1-colour`, `m1-beams`, `m1b-merge`, `l3-waveguide-tubes` | 4 kB |
| [`raw/beam-m1-tables-2026-12-13.txt`](results-data/raw/beam-m1-tables-2026-12-13.txt) | my run of `m1_validation_and_speed_tables` at `af2044c` | 52 lines |
| [`raw/beam-m1b-merge-2026-12-13.txt`](results-data/raw/beam-m1b-merge-2026-12-13.txt) | my run of `m1b_merge_bench_and_profile` at `af2044c` | 21 lines |
| [`raw/j2-rqmc-report-sections-20-21.md`](results-data/raw/j2-rqmc-report-sections-20-21.md) | report §20 and §21 copied from the experiment branch (they are not on `main`) | 37 kB |
| [`raw/reference-index.csv`](results-data/raw/reference-index.csv) | every reference value in §5 in machine-readable form: subsystem, quantity, value, tolerance, test, commit; 37 rows (l3, m2, m3) added by the second amendment, 41 (l4, l5, python) by the third, 41 (spectral, colour, python) by the fourth and 53 (m1c, roof, viewer) by this one | 276 rows, 39 kB |

Nothing here is over 1 MB, so every raw file can be opened directly; no summary
stub was needed. Nothing was moved out of another worktree — the two files taken
from other trees (the J2 report sections and the branch logs) are copies.

This amendment added five reports and 41 index rows, and refreshed the commit
log from 79 to 85 commits. Four of the five reports are the L4 and L5 pair, one
per branch and one per review; the fifth is the prism builder's bindings report,
copied into the directory for the record only, because its content is already in
§2 and §5.8 and it names no number this document does not already carry. It
added no bench output because none exists to add: the L4 and L5 measurements
live in the two crate reports (`docs/l4-differentials-report.md`,
`docs/l5-kde-report.md`) and in the `#[ignore]`d tests they name, whose printed
lines were quoted into §5.15 and §5.16 rather than copied a third time.

This amendment added two reports and 41 index rows, and refreshed the commit log
from 85 to 88 commits. Both reports are the hero and colour pair: the H
completion message, which still carries the two claims that were withdrawn, and
the C review that replaced the circular edge reference. They are copied for the
record and cited where they are the only source — §2 rows 82 and 86, and §7
items 23–25 and 27. The 41 index rows are the 21 `spectral`, 18 `colour` and 2
`python` rows that §5.18 and §5.19 tabulate. No bench output was added, for the
same reason as last time: the numbers are the `#[ignore]`d benches' printed
tables, in `docs/hero-wavelengths-report.md` and
`docs/colour-eyebox-report.md`, both on `main`.

The main document links to the worker reports by relative path from
`docs/results.md`, so they read `results-data/worker-reports/…`, and to the raw
files in this table as `results-data/raw/…`.

This amendment added seven reports and 53 index rows, and refreshed the commit
log from 88 to 93 commits. Six of the seven are the work's own record — the M1c
report, the reweight guard, the roof report with its review, and the viewer's
dashboard report with its review — and the seventh is the owner's 2026-12-13
scope brief for this document, copied for the record and cited for no number
(§7, "What could not be read"). No bench output was added: the M1c numbers are
the `#[ignore]`d 15-run ablation's printed table in
`docs/m1c-reweighting-report.md`, the roof's are test assertions in the three new
test files, and the viewer's captures are in
`viewer/taffeta-viewer/colour-report.md` — all on `main`. The 53 index rows are
the 17 `m1c`, 24 `roof` and 12 `viewer` rows that §5.20, §5.21 and §5.22
tabulate.

The 2026-12-20 amendment adds no file to `docs/results-data/` and changes
nothing there: it edits only `docs/results.md`. The worker-report directory
stays at 104 files, the reference index at 276 rows and the main log at 93
commits; the new work's sources are the crate reports on `main` —
`docs/obvhs-broadphase-report.md`, `docs/coating-side-report.md`,
`docs/coating-side-audit.md`, `docs/reweight-stokes-report.md`,
`docs/reweight-perf-report.md`, `docs/reweight-optimize-assessment.md`,
`docs/stokes-rotation-report.md` and `viewer/taffeta-viewer/refine-report.md` —
plus the commit bodies and the tests read for names and tolerances. No bench
output was copied because the new tables are printed tables inside those reports
and tests.

## 9. Change log of this document

| Date | Change |
|---|---|
| 2026-12-20 | Work since `1ada628`: `602e3b1` (`obvhs` wide BVH behind `BroadPhase`, opt-in), `b07b717` (viewer refinement), `bd4f01d` (coating side, standalone in-coupling prism, cascade on the facet builder), `d5b98f6` (coating-side audit), `acb5f6b` (incidence-aware scalar re-weighting, detector Stokes in detector axes), `891c48a` (cost benchmark), `b12f53d` (optimizations), `736a146` (Stokes rotation), with the plan entries for D1/D2 and the optional Stokes deposit. §2 gains rows 96–104 in three new dated subsections (2026-12-15, 2026-12-16, 2026-12-17) and a note on the old H2 numbers; §3.2–§3.4 gain impact rows and §3.8 six defects; §4 gains 4.21–4.24; §5.23–§5.28 are the new reference sections (three tables each) with "which method when" renumbered from §5.23 to §5.29 and six rows added for wide-BVH selection, coating side, the in-coupling prism, incidence-aware scalar tables, detector-frame Stokes and the unbuilt coherent/projecting detectors; §6 updates M4 and the suite context and opens rows for the `obvhs` default, scalar build/bytes overhead, the Stokes deposit cost/O1, and D1/D2; §7 gains items 39–46; §8 records that this amendment edits only `docs/results.md` and leaves the raw-data files untouched; §1 flags its counts as the 2026-12-14 snapshot. Corrections recorded as corrections: the coupler media swap (1.40 had arrived at 1.3507; facet numbers regenerated and film grade 20 → 50 nm became 30 → 60 nm), the wedge rejection, the Sobol H2 reference replacing the aliased grid, the refused ambiguous scalar tables, the mixed-basis Stokes sums, and the narrowed film-grade claim; earlier sections keep their old numbers with notes pointing to §5.25–§5.28. Sources: `docs/obvhs-broadphase-report.md`, `docs/coating-side-report.md`, `docs/coating-side-audit.md`, `docs/reweight-stokes-report.md`, `docs/reweight-perf-report.md`, `docs/reweight-optimize-assessment.md`, `docs/stokes-rotation-report.md`, `viewer/taffeta-viewer/refine-report.md`, `docs/viewer-plan.md`, the commit bodies and a read of the test files for names and tolerances. No bench and no test was run for this amendment. |
| 2026-12-14 | The viewer's colour dashboard (`a272d66`), M1c re-weighting (`a754dce`), the roof prisms and the pentaprism (`2bd2ae7`), and the plan after them (`11f7ac2`), with each review folded in: §2 gains rows 88–95 in a new 2026-12-14 subsection, §3.6 the M1c entry that replaces "M1c is still not started" plus two rows on what the roof work fed back and unblocked, §3.8 ten more first-version defects, §4.18–§4.20 the three solution paths, §5.20–§5.22 the reference material (three tables each) with "which method when" renumbered from §5.20 to §5.23 and nine rows added for re-weighting, the merge policy the table needs, the three tables, the culled bound, the depth caveat, the prisms, the mirror wall, the roof oracle and the viewer's ΔE00, §6 the M1c, viewer-colour and roof rows closed and P1–P4 plus the sequential dispersing-wedge presets opened, §7 items 29–38, and §8 seven reports, 53 index rows and the commit log refreshed from 88 to 93 commits, with §1's source counts recounted by its own rule. Sources: `docs/m1c-reweighting-report.md`, `docs/roof-pentaprism-report.md`, `viewer/taffeta-viewer/colour-report.md`, four commit bodies, seven worker reports, and a read of the test files for names and tolerances. No bench and no test was run for this amendment. |
| 2026-12-14 | Hero wavelengths (`092b8c5`) and colour per eyebox cell (`5980505`), with the corrections each review folded in: §2 gains rows 82–87 in a new 2026-12-14 subsection, §3.8 seven first-version defects, §4.16 and §4.17 the two solution paths, §5.18 and §5.19 the reference material (three tables each), §5.20 (the "which method when" table, renumbered from §5.17, with six rows added for the hero density and Split against Terminate, M1 at 64 λ, Nearest against CIC at an edge, the shared-bandwidth KDE and the monochromatic path), §6 the colour-per-cell row closed and four rows opened, §7 items 23–28 plus the Python counts in item 10, and §8 two reports, 41 index rows and the commit log refreshed from 85 to 88 commits, with §1's source counts recounted by its own rule. Sources: `docs/hero-wavelengths-report.md` and `docs/colour-eyebox-report.md` on `main`, the two worker reports, the two commit bodies, the plan's "After Phase K: multi-line spectral source and hero wavelengths", and a read of the test files for names and tolerances. No bench and no test was run for this amendment. |
| 2026-12-14 | L4 ray differentials (`11c9f60`) and L5 adaptive KDE (`e69cf62`), with the reviews that followed each: §2 gains rows 74–81, §3.1 and §3.2 the differentials-on costs and the off-path A/B rows, §3.5 seven estimator rows, §3.8 the four first-version defects, §4.2 the two rows that read "designed, not built", §4.14 and §4.15 the solution paths, §5.15 and §5.16 the reference material, §5.8 the wheel's counts (111 pytest, 152 names), §5.17 (renumbered from §5.14, with six estimator rows added) the decision table, §6 the L-series row closed plus three new rows, §7 items 18–22, and §8 five reports and 41 index rows with the commit log refreshed to 85 commits. Sources: the two crate reports on `main`, the four L4 and L5 worker reports, two commit messages with bodies, and a read of the test files for names and tolerances. No bench and no test was run for this amendment. |
| 2026-12-14 | The prism builder, at the head of `opticsWolf/prism-py` when it was written (now `ed2cc73`, `d1523b9`, `c021995` on `main`): §2 gains rows 71–73, §3.7 the `Frame` bug's impact, §4.13 the solid-versus-row-stack path, §5.3 the prisms' reference values, §5.8 the wheel's new counts (105 pytest, 130 names), and §7 item 17 corrects the affected-population claim. The wheel was built in that revision, so those counts are measured rather than quoted. |
| 2026-12-13 | First version. Written at `af2044c` on branch `opticsWolf/results-doc`. Sources: 73 commits on `main` with bodies, the `experiment/j2-rqmc` log and report §20–21, six other branches and their worktrees, `docs/plan-2026-12.md`, `docs/format-1.md` headings, the test assertions, 84 worker reports, and two ignored benches plus four test files re-run on 2026-12-13. |
| 2026-12-13 | Amendment for `af2044c`, `0c3a228`, `971810e`, `03b6244`, `1e3dcee` and `4b12e94`, written on branch `opticsWolf/results-amend`. Added timeline rows 67–70, seven impact rows, solution paths 4.10–4.12, reference material 5.11–5.13, six open-target rows and disagreements 11–16; refreshed the commit log to 79 commits, added six worker reports and 37 rows to the reference index. Sources: the commits with bodies, the plan's "Review notes (2026-12-13, later)", six new worker reports, and a read of the test files for names and tolerances. No bench and no test was run for this amendment. |

Things a later revision should pick up:

- M1c is done (`a754dce`), and T1–T6 tolerancing plus the D1, D2, O1 and A7
  work have landed; §6 now names T7b drawing sheets, STEP export and the remaining items. The
  hero-wavelength source, colour per eyebox cell and the viewer's colour
  dashboard are done (`092b8c5`, `5980505`, `a272d66`), and what they leave is
  the list below.
- The differential transport for any new direction-changing `Transmitted`
  interaction, which `11c9f60` refuses by name until it is written; and a
  footprint-aware KDE, if the sharp-edge case is ever worth closing inside the
  KDE rather than by routing it to tubes or differentials.
- A second curved or freeform bench for L3, which currently rests on one curved
  plate and one point source.
- Any re-measurement of the M1/M1b ratios on an idle machine, which would settle
  the §7 rows 1 and 2, and of M2's 1.47× against a tabulated baseline, which
  would settle row 16.
- The roof prisms are built (`2bd2ae7`). P1 validates the pupil split and
  finite ridge on the Amici. P2 validates phase correction on both roofs
  and the metal presets on the pentaprism's separate reflector. P3 is
  validated: the shared-face builder serves the cemented Amici and beamsplitter
  cubes, while the two air-spaced erectors keep their earlier merge path. P4 and
  the sequential dispersing-wedge presets remain open.
- The viewer refinement (`b07b717`) is in §5.24; the zero-copy GPUI viewport,
  STEP export and side-panel spot/eyebox maps remain plan V6 items.
- `obvhs` is opt-in only (`602e3b1`, §5.23): what is left is a per-scene-shape
  trigger, a hybrid distance-ordered wide walk and a measurement under
  `x86-64-v3`. The rest of §6's deferred dependency rows stay open.
- The incidence-aware scalar table is exact at depth 14 but still pays build
  `1.03–1.21×` and bytes `1.05–1.25×` against `d5b98f6`; O1 direction-and-bin
  rotation is implemented in `Eyebox::accumulate`, with paired ratios `0.70`,
  `0.69`, `0.74` on a loaded machine and `6.135 → 4.023 µs` on a quiet one.
  D2 detector summation is available for polarized, unmerged M1, with the D1
  projecting sensor applied before the sum (§5.34). Both have Python bindings.
- Python covers detectors, sensors, metal and phase coatings, coated roof prisms and
  their polarized pupils ([report](f6-python-detectors-coatings-report.md): 4935 and
  16,762 floats equal Rust's), and ghosts, hero footprints and assemblies
  ([report](f6-python-ghosts-assemblies-report.md): 1580, 47,020 and 9488).
- Python reads, edits, checks, builds and writes Format 1 documents and exports systems
  to them ([report](f6-python-format1-report.md)). All 1974 lenses survive the round trip
  through a `dict` and through text; an exported system agrees to 1e-12 after re-reading.
- Hero ray seeds come from `Rng::stream_seed` since `a381a5ec`. No figure here moved.
- The missing timings were taken on a quiet machine on 2026-12-24, and the two long
  sweeps finished on 2026-12-25. A PGO wheel is about 10 % faster on the slab on one thread, and between
  3 % slower and 2 % faster on all threads, so it stays opt-in. Hero time grows in step with N on a coated cascade, ray
  differentials cost 1.33× on one thread and 1.19× on 32, and the Stokes deposit costs
  4.4–6.2× the scalar one when the direction changes with every hit. An absolute
  `energy_cutoff` can bias wide hero bundles. See the
  [F7 report](f7-measurements-report.md).
- The pseudo-random rows of §5.18, §5.19 and the sampled-source sections were
  measured before those points got their own seed domain (`4974c6a3`). The
  [small-items report](followup-small-items-report.md) lists the
  repeated values; none changes a verdict. The two long sweeps have been repeated too:
  Sobol needs 18.5× fewer rays on 40 facets, where the first run said 20.5×.
- The ghost analysis takes polarized light and light from outside the entrance pupil,
  and all 18 ghosts of two lenses agree with Optiland to 2.1e-11 mm and 3.1e-13 in
  power ([report](ghost-analysis-report.md#extensions-2026-12-25-f12)). Fourth-order
  ghosts are an option.
- The non-sequential engine split a ray again on the curved surface it had just left when
  the hit lay near a vertex at the scene's origin. Fixed on 2026-12-25
  ([report](ghost-analysis-report.md#a-fault-found-in-the-non-sequential-engine)). Scenes of
  planes were not affected, and no pinned figure moved.
- The wide-BVH and tube-raster experiments are done ([F11 report](wide-bvh-report.md)).
  `WideBvh`, four boxes at a node and walked by entry distance, replaces the open
  "hybrid walk" item of §5.23. It is bit-identical to the linear scan and 1.15–1.24× faster
  than `Bvh` on the cascade, and it is now the default from six surfaces up, so §4.21's
  verdict for `Bvh` and the seven-surface crossover are superseded. The single-threaded tube map costs 9.5 % of the trace, from 10.6 %, so
  the 15.6 % and 47.0 % rows of L2 are out of date (now 9.5 % and 38 %).
- The facet-array times quoted from milestone report §17.4, §17.5 and §17.9 (14.8,
  26.1, 13.4, 22.43 and 169.33 ms among them) predate the coupler fix `bd4f01d`. The
  seeded batch counts and errors in those tables have changed too. Both were repeated
  on 2026-12-24 ([F7 report](f7-measurements-report.md), section 5); the verdict stands.
- `TraceConfig::with_relative_cutoff` measures the energy cutoff against the launch weight
  ([report](hero-cutoff-and-width-report.md)). With an absolute cutoff of 1e-6 the N-BK7
  cascade drops 0 %, 0.9 % and 14 % of the input at N = 1, 4 and 8. With a relative cutoff of
  0.1 it drops 5.8 %, 5.7 % and 5.7 %. Per-wavelength ledger entries of hero traces with
  `DispersionPolicy::Split` were booked in the first slot before; their sums were right.
- Curved images in the sequential engine: `SurfaceSpot`, the `on_surface` variants of the MTF
  and `per_true_area` measure along the surface; the defaults stay projected. In the Navarro
  eye at 40° they agree with a separate meridional trace to 2e-6 µm
  ([report](curved-sensor-report.md), section 8). Rays aimed at the edge of the stop now pass
  it in every tracer (section 7). No pinned figure moved.
- Laser gain G1 to G4 ([report](laser-gain-report.md)): crate `taffeta-gain`, both tracers,
  pulses, ghosts, Format 1 scenarios and Python. The calculated values of a published CO₂
  amplifier are reproduced within 0.2 % or half a printed digit. Ghosts of pumped parts agree
  with the non-sequential tracer to 1e-13 in power. Not timed.
- Glass can absorb along the path ([report](bulk-absorption-report.md)), in both tracers and
  off by default. Catalogue glasses use their measured internal transmittance: 10 mm of N-BK7
  transmit Schott's printed 0.292, 0.967 and 0.998 at 300, 350 and 546 nm within 1.5e-3.
  The packets carry it and agree with the scalar loop to 1e-12; their speed with it is not
  measured.
- The beam tracer includes that absorption exactly, also behind tilted facets, where a beam
  leaves the glass brighter on one side. Its density agrees with single rays to 1e-10 or
  better at every hit in a plate, two wedges and a block with tilted mirrors. Merging, the
  coherent detector, the re-weighting tables and the control variates carry it. Not timed.
- Polarized re-weighting tables applied the reflectance of an ideal coating where light is
  totally reflected. They now keep the full reflection, as the traces do.
