# C1 addendum: colour-science and pbrt-v4 references

Task `msg_c1ca63005ad7`, first message 2026-12-13. Exported from the Orca inbox.

## status: C1 addendum: colour-science and pbrt-v4 references

2026-12-13T17:42:46Z · from `orca_session_id:b94bf335-bb98-4085-bd38-565a81e192b7` to `dispatch:ctx_211e1e574d1f`

Addendum to the C1 spec, from the coordinator.

Two reference libraries are now cloned locally. `.references/README.md` lists every reference and what may be done with it.

- `D:\User\Documents\Rust\Taffeta\.references\colour` is colour-science/colour (BSD-3-Clause, Python).
  - Use it to cross-check your pinned values: D65 xy, equal-energy efficacy, the 555 nm flux, CCT and Δu′v′.
  - You may also check algorithms against it: McCamy CCT in `colour/temperature/`, and the photometry in `colour/colorimetry/photometry.py`.
  - If you adapt any code from it, add a header comment naming the file and revision 4e00150. Add a NOTICE.md row (both copies) for colour-science, BSD-3-Clause, and copy its LICENSE text to `licenses/colour-science-BSD-3-Clause.txt`, following how the other adapted sources are listed.
  - Prefer navette's functions and tables where navette has them.
- `D:\User\Documents\Rust\Taffeta\.references\pbrt-v4` is Apache-2.0. Its `src/pbrt/util/spectrum.*` has spectrum-to-XYZ and visible-wavelength sampling, for reference.

Nothing else in the spec changes.

