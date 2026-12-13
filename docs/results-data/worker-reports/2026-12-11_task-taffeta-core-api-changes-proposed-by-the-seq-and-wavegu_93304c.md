# Task: taffeta-core API changes proposed by the seq and waveguide milestones,...

Task `task_18371993304c`, first message 2026-12-11. Exported from the Orca inbox.

## worker_done: Core API: interaction kind, per-interaction coating, guided order 0, index guard, surface role

2026-12-11T06:50:52Z · from `term_fe2c391c-560c-4099-8e98-b10b1c9d5c5d` to `run:run_50cc0fa66d3a`

Implemented all six proposed core API changes: InteractionKind and Interaction::kind() with a derived is_reflective(), Interaction::coating() plus a Coated wrapper and Regional resolving the region's coating into the Context, Diffractive::guided_order0 with the silent evanescent block removed and a TIR fallback for transmitted orders, a non-finite index guard at the top of Surface::trace and Surface::interact, SurfaceRole in taffeta-seq (stop/image roles driving effective_stop, image_index, bfl and the analyses) with the shadow SurfaceAction enum deleted, and the Frame::folded TIR convention in docs. All existing seq and waveguide tests keep their measured numbers (Cooke 50.001378, Double Gauss 100.207237/61.420024, waveguide 0.3/0.21/0.147/0.1029) and GuidedGrating's own tests are unchanged now that it is a preset over the core type; counts went 131/73/56 to 139/77/58 for core/seq/waveguide, cargo test --workspace is 525 passed and cargo clippy --workspace --all-targets is silent apart from the root manifest's unused taffeta-io dependency. Nothing is committed and nothing outside crates/taffeta-core/src (except polarization/ and coating.rs), crates/taffeta-seq and crates/taffeta-waveguide was edited; the per-item report with signatures, deletions, new tests and counts is at crates/taffeta-seq/docs/core-api-report.md.
