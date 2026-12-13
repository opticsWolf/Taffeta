# Task: taffeta-io — first milestone: Zemax .zmx reader/writer into a format-ne...

Task `task_49b72cc80b4a`, first message 2026-12-11. Exported from the Orca inbox.

## worker_done: taffeta-io .zmx reader/writer: 99 tests pass, clippy clean

2026-12-11T06:52:10Z · from `term_44fb4e15-747f-4efe-abf6-af1eb892bc62` to `run:run_50cc0fa66d3a`

Built crates/taffeta-io from optics-formats and tpt-optics-io: text::decode (UTF-8 with and without BOM, UTF-16 LE/BE, UTF-32, Windows-1252), a format-neutral mm/nm model with no taffeta-seq dependency, and zmx::read/zmx::write for Zemax .zmx with UNIT applied to lengths, curvatures and even-asphere terms by the exponent rule, unknown lines kept in extra_lines, and solves and pickups preserved verbatim and flagged in warnings; 99 tests in 8 targets pass and cargo clippy -p taffeta-io --all-targets reports zero warnings. Fixed 15 upstream defects, the worst being OpticsLab parsing UNIT and never applying it so centimetre and inch files read as millimetres, an unknown TYPE silently becoming Standard, the same reader dropping a non-zero PARM on a standard surface and solve fields on every surface record, and a writer that emitted neither UNIT nor WAVM; all 13 fixtures, including six real UTF-16 OpticStudio dumps with mirrors, coordinate breaks and offset apertures, now read, write and read back to an equal model, and anything that would change geometry and is not modelled is an error naming the 1-based line and the operand. Nothing is committed, only crates/taffeta-io changed and no dependency was added; left for later are OpticStudio bookkeeping operands (SCBD, MIRR, SLAB, POPS, FLOA, FWGN), preserved in extra_lines and warned about, and the conversion into taffeta-seq.
