# L5: adaptive KDE and Python bindings for light-level maps

Task `task_71d090a88d14`, first message 2026-12-14. Exported from the Orca inbox.

## worker_done: L5 adaptive KDE and Python bindings complete

2026-12-14T01:32:31Z · from `structworker_94b6c1f4-f512-4178-b429-7e87ec0088e7` to `run:run_50cc0fa66d3a`

Implemented AdaptiveKde (kiddo k-NN and Abramson pilot-density) and ProgressiveKde (Hachisuka et al. 2008) in taffeta-core, plus L1-L5 irradiance, M3 weight-window, and M2 control-variate bindings in taffeta-py with stubs, changelog, example, and numerical pytest tests, committed on opticsWolf/l5-kde (30121dc). Both adaptive KDE rules beat Opossum fixed Silverman by more than 2x at 10^2-10^4 hits (15.3/6.7/2.8/2.0% k-NN and 14.6/6.5/2.5/1.7% Abramson peak error, 13.8-24.1 ms at 10^5 hits, 129.8-270.9 ms at 10^6), conserve energy to < 1e-12 with reflected boundaries, are bit-identical across 1/4/8 threads, and pass all workspace cargo test, clippy, doc, fmt, mypy --strict, and 111 pytest checks. Nothing is left on this branch; review and merge remain with the coordinator.
