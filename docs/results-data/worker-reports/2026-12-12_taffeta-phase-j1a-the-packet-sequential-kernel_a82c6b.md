# Taffeta Phase J1a: the packet sequential kernel

Task `task_a72caba82c6b`, first message 2026-12-12. Exported from the Orca inbox.

## worker_done: J1a packet accuracy and speed gates passed

2026-12-12T08:33:56Z · from `structworker_c4dc28ba-d318-46d3-a2a6-cddfc939c93f` to `run:run_50cc0fa66d3a`

Implemented the four-lane bundle and automatic analysis dispatch with resumed scalar fallbacks, documented the supported prescriptions and refusal cases, and passed the per-ray accuracy gate and pinned analyses in the default and PGO v3 builds. The shared-machine default and PGO v3 speedups were 3.23x and 5.57x for Cooke, 2.43x and 3.17x for the eight-thread MTF pupil, and 2.05x and 2.43x for the eight-thread combined analysis, with Forbes at parity and wide reaching 3.714 million versus 2.901 million rays per second on the plain array comparison. Workspace tests, all-target Clippy and warning-denied docs passed, and the linked report contains the full table and coverage for the quiet-machine review and the J1b Jones and PRT follow-up.
