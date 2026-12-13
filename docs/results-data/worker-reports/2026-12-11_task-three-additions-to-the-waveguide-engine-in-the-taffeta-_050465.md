# Task: three additions to the waveguide engine in the Taffeta Rust workspace (...

Task `task_2902eb050465`, first message 2026-12-11. Exported from the Orca inbox.

## worker_done: Waveguide: side walls, 2-D grading, sub-bin eyebox (91 tests, throughput held)

2026-12-11T07:22:21Z · from `term_22755628-9b78-41df-8d9a-a6b8a6b5d3cf` to `run:run_50cc0fa66d3a`

Added all three waveguide changes inside crates/taffeta-waveguide only: four selectable edge walls (Edge/EdgeWalls/WallBehaviour, absorbing by default, polished Fresnel/TIR, coated) booked in a new TraceResult::edge bucket so the ledger is delivered+absorbed+edge+cutoff+escaped=input, Table2D plus SeparableProfile graded profiles (bilinear, clamped outside, documented), and opt-in cloud-in-cell sub-bin eyebox deposition (SubBin::Nearest default, border weight folded onto the edge cell so it is conserved). 91 tests pass (50 lib + 41 integration, up from 58) and clippy --all-targets is clean for the crate, with milestone 1's numbers reproduced unchanged (series 0.3/0.21/0.147/0.1029, delivered 0.7599, graded flat map) because the three open-tube fixtures now call EdgeWalls::open(); throughput on the existing benchmark is 1.73-1.80 M rays/s after against 1.68-1.75 before, and a new A/B test shows the absorbing rim costs one extra hit per ray and about 12 percent on that fixture from the four extra surfaces in the linear scan. What is left is outside this task: cargo test --workspace is green except taffeta-coatings --lib, which a concurrent worker is mid-refactor on (a different lut test fails on each run) and CascadeBuilder still has no rim, both noted in crates/taffeta-waveguide/docs/milestone-2-report.md. No core change was needed and nothing was committed.
