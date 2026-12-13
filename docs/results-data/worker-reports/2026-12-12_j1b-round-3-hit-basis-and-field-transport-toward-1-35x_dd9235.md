# J1b round 3: hit basis and field transport toward 1.35x

Task `task_e92363dd9235`, first message 2026-12-12. Exported from the Orca inbox.

## worker_done: J1b local Jones transport measured and verified

2026-12-12T18:12:11Z · from `structworker_c4dc28ba-d318-46d3-a2a6-cddfc939c93f` to `run:run_50cc0fa66d3a`

Implemented branchless basis selection and local Jones transport, added field-only output without PRT, and documented the ablation and timings in MILESTONE §18. Against packet scalar, explicit/bare ratios were 1.30x/1.31x default and 1.12x/1.13x PGO v3 for field-only output, 1.81x/1.81x and 1.48x/1.47x with the operator, and 1.89x/1.89x and 1.59x/1.59x with expanded PRT. Both packet modes passed the 1e-12 fixture gate including explicit Fresnel and Navette, workspace tests and warning checks passed, the 32-pair scalar polarized A/B was +1.0% with overlapping interquartile ranges, and the full operator remains above 1.35x on these shared-machine measurements.
