# Task: add the reference glasses that the seq presets need to taffeta-materials

Task `task_1d2ac9fbc194`, first message 2026-12-11. Exported from the Orca inbox.

## worker_done: Reference glasses SK16, N-SF5, S-LAM3, S-BAH11 in presets()

2026-12-11T06:43:52Z · from `term_df7213b0-3545-429e-ac73-11a5286fe707` to `run:run_50cc0fa66d3a`

Added all four reference glasses to taffeta_materials::presets() as transcibed refractiveindex.info Sellmeier fits with their validity ranges, plus three tests: catalogue n_d to 1e-5 and V_d to 0.1 in tests/library.rs, and preset-versus-YAML equality to 1e-12 at five wavelengths through the crate's own refindex reader in tests/database.rs; cargo test -p taffeta-materials is 112 passed, 1 ignored, and clippy reports nothing from taffeta-materials. Every catalogue value reproduced (n_d within 3e-6, V_d within 0.004), but data-nk/glass/schott has no SK16.yml: the Schott 620603 crown is published as N-SK16 (nd 1.62041, Vd 60.32) so it is registered under that name with SK16 as an alias like N-BK7/BK7, while hikari/SK16.yml is Hikari's melt (Vd 60.28) and available if that is the intended glass. NOTICE.md already covers refractiveindex.info (CC0) material data so it is unchanged, nothing is committed, and the only thing left is the taffeta-seq fixtures another worker will switch to these presets; full per-glass coefficients, ranges and numbers are in the report path.
