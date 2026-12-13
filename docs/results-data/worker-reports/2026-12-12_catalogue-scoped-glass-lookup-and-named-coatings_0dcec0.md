# Catalogue-scoped glass lookup and named coatings

Task `task_00f28c0dcec0`, first message 2026-12-12. Exported from the Orca inbox.

## worker_done: Catalogue lookup and coatings implemented

2026-12-12T21:07:08Z · from `structworker_1af0dc8f-edff-44b1-b2c5-9740955d9c8c` to `run:run_50cc0fa66d3a`

Implemented exact-case-first, then ASCII-folded glass and coating resolution with catalogue order, winning-rank findings, GCAT fallback findings, document-scoped models and aliases, and surface coating application, with the changed files listed in the report. An unknown coating without fallback is a build error unless optional is true, which emits CoatingDropped, and workspace tests passed with 998 successes, strict Clippy had zero warnings, all eight examples passed schema validation, and no existing expected values or digests changed. Full strict rustdoc is pending four broken links in the concurrent Python edits, and ten controlled interleaved pairs against 3511905 gave median packet-benchmark latency changes from -2.46% to +1.78%, so the requested 1.5% band remains unmet across all cases.
