# Task W10 of docs/plan-2026-12.md: import Zemax DGRATING surfaces. Read that p...

Task `task_ba5936f80d02`, first message 2026-12-11. Exported from the Orca inbox.

## worker_done: DGRATING imports: 18 of 18 fixtures, grating equation pinned

2026-12-11T12:13:13Z · from `term_f1535690-a958-4ce2-8a2f-1490607c0304` to `run:run_50cc0fa66d3a`

Read DGRATING as PARM 1 = line density in lines per micrometre (0.2 -> 5 um period, confirmed by the file's own geometry and by Optiland's -0.1174 direction for the same design) and PARM 2 = the traced order (-1), stored on FormatSurface::diffraction_grating and mapped to a new taffeta-seq Row::grating that builds core's Diffractive::ideal with the grating vector along local +y. All eighteen fixtures now import (the import table in crates/taffeta/MILESTONE.md reads 18 of 18), and crates/taffeta/tests/grating.rs pins the fixture's rows and findings, the grating equation n2 sin t2 - n1 sin t1 = m lambda/d to 1e-12 at 486.1327/587/656.2725 nm for three fields, a hand-derived image landing point (axial -3.5465252528222186 mm = 30 tan(asin(-0.1174)) at 1e-12; 10 deg field 1.6901210986431563 mm at the aimer's 1e-9 mm residual), and an evanescent order reported as BlockReason::Evanescent plus a trace_through error. Nothing is left: cargo test --workspace passes (731 tests, 0 failures) and clippy is clean on taffeta-io, taffeta-seq and taffeta; taffeta-core was not touched, and system.rs/trace.rs needed no change because the sequential trace already reported an evanescent order explicitly.
