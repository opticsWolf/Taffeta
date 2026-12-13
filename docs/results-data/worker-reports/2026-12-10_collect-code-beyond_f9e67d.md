# Collect code: beyond

Task `task_bfca03f9e67d`, first message 2026-12-10. Exported from the Orca inbox.

## worker_done: AREA=beyond collected: 41 files, 14,158 lines, MANIFEST.md

2026-12-10T21:24:01Z · from `term_fec15dd6-6d8b-4195-9614-e534292c2ea6` to `run:run_50cc0fa66d3a`

Collected 41 Rust files (14,158 upstream lines) for the beyond area into collect/beyond/src as verbatim copies with the single required header, plus collect/beyond/MANIFEST.md, taking OpticsLab for the optics-facing layers (merit, operands, variables, DLS, global, hammer, the whole tolerance crate, .zmx, CODE V .seq, OSLO .len, JSON project files, DXF/SVG/STL/OBJ export, ISO 10110 sheets) and tpt-optics for the generic solver layer (LM/SA/GA, named params, exact gradients, sweeps, glass map, unit-correct .zmx reader, text decoding). I found that the OpticsLab .zmx parser accepts UNIT but never applies it and only preserves SOLVES/PICKUP, that codev.rs and oslo.rs are structural clones of each other, that the same XorShift RNG exists in three copies, that two needed files are staged by nobody (optics-core/src/tessellate.rs for cad.rs, tpt-optics-core/src/rng.rs for the solver layer), and that optics-formats/src/presets.rs and tpt-optics-io/src/glass.rs were already staged by the seq and materials areas so I did not duplicate them. Nothing is adapted, integrated or committed; the Optiland translation work is listed as gaps G1-G11 with module paths and line counts, and the manifest gives the nine-step porting order, every cross-area dependency and the tests worth porting.

Evidence.

Files (upstream line counts): optics-optimize 8 files: lib 449, error 35, merit 179, operands 417, variables 220, dls 251, global 299, hammer 152. optics-tolerance 7: lib 471, error 31, distribution 122, operand 291, sensitivity 259, monte_carlo 212, inverse 145. optics-formats 10 source + 3 test files: lib 853, error 66, model 485, parser 493, serializer 148, codev 710, oslo 677, iso10110 339, cad 778, project 393, tests e2e 277, fuzz 243, golden_cross_validation 252. optics-engine examples: 01 135, 02 96, 03 187, 06 112. tpt-optics-design 7: optimize 762, params 204, gradient 541, operands 448, tolerance 627, sweep 344, glassmap 344. tpt-optics-io 2: zmx 922, text 189.

Verification: for every one of the 41 copies, tail -n +2 <copy> | diff - <source> reported identical (41 OK, 0 mismatches), so each copy equals its source apart from the one added header line; every origin is OpticsLab c17e08a5 or tpt-optics 2169dbe7, both MIT OR Apache-2.0, and git status shows only the untracked collect/ tree.

Manifest summary (318 lines): target crates taffeta-optimize, taffeta-tolerance (optional, may start as a module) and taffeta-io; per-feature best-of tables with the reason each source wins; 12 cross-area dependencies including the two unstaged files (optics-core/src/tessellate.rs 419, tpt-optics-core/src/rng.rs); 11 defects to fix (UNIT ignored, solves preserved but not parsed, RNG triplication, normal-equation LU with no scaling, hard-coded ISO 10110 tolerances, filesystem I/O inside the format library, no_std/alloc conversion); gaps G1-G11 with Optiland module paths and line counts; 9-step porting order; about 50 upstream tests to port plus the Optiland golden data paths (tests/zemx_files, tests/golden/fixtures, tests/test_iso10110.py).
