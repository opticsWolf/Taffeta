# Make navette the basis for dispersion formulas

Task `task_e3ddef507dd9`, first message 2026-12-10. Exported from the Orca inbox.

## worker_done: Materials restructured on navette: 254 tests green

2026-12-10T22:13:56Z · from `term_ef78099e-8a88-41fb-be11-0de01a4276d7` to `run:run_50cc0fa66d3a`

Restructured the materials area as directed: taffeta-core keeps only the dependency-free API (the Material trait, Environment, Constant, Vacuum, MaterialLibrary, lines and the Abbe number, 595 lines, no navette or ndarray dependency, Air no longer exported), while crates/taffeta-materials now evaluates every formula through navette: Sellmeier up to 3 terms, Cauchy, Lorentz, Drude, Drude-Lorentz, the linear table kernel and the constant kernel come from navette, and Schott, longer Sellmeier fits, refractiveindex.info formulas 1-9, Herzberger, Conrady, Handbook 1 and 2, Extended 1 and 2 and cubic-spline tables are Taffeta Dispersion impls behind the NavetteMaterial adapter, with air, thermal, model glasses, presets and the rewired refractiveindex.info and AGF readers. cargo test --workspace passes with 254 passed, 0 failed and the 1 ignored timing report, cargo clippy --workspace --all-targets shows no new warnings, and the added parity tests show navette Model::Sellmeier and SellmeierN agreeing to 1e-12 on N-BK7 (observed 0) and nk_on over 1000 points equalling 1000 nk calls for a formula, a linear table, a cubic table and air. The full report with line counts, golden values and the release timing (old nk_on 3.8 microseconds, new nk_on 14.1 microseconds, 1000 single nk calls 57 microseconds) was recorded as a status note on this task, and NOTICE.md still wants a navette wording update plus an ndarray row because that file was outside what I could edit; nothing is committed.
