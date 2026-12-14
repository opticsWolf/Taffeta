# Roof prisms and pentaprism

Task `task_35214e7685e3`, first message 2026-12-14. Exported from the Orca inbox.

## worker_done: Roof prisms and the pentaprism delivered

2026-12-14T15:29:45Z · from `term_5966a5d2-86ae-48c3-84a5-898d48428ff6` to `run:run_50cc0fa66d3a`

Delivered on `opticsWolf/roof-penta`, commit `cc08c4e` (local, not pushed).

1. `PrismSection::pentaprism(face_mm)` + `Pentaprism`: five working faces, angles
   90°/112.5°×4, entrance ⊥ exit, reflectors at 45°, truncation from closure
   (0.648848·L). Reflectors `WallBehaviour::Mirror` by default (new: an ideal
   refractor-free mirror — 22.5° is below the critical angle). Roles exposed
   (`entrance`, `reflecting_a`, `truncation`, `reflecting_b`, `exit`). Doc comment
   explains why the deviation is exactly `R(90°)` about the mirror-line for finite
   directions: the exit face is the entrance face carried by the same rotation, so
   the two refractions cancel exactly, not paraxially. Tests (`tests/pentaprism.rs`,
   7): quarter turn for 24 directions in and out of section ≤2.9e-16, det +1 /
   `MᵀM = I` ≤4.4e-16, Fresnel leak when polished, ledger closed.

2. `solid.rs`: general convex solid of plane facets (`Polyhedron`,
   `PolyhedronBuilder`, `HalfSpace`, `from_half_spaces`) with watertight shared
   corners, per-face outward `+z`, per-face `WallBehaviour`. `roof.rs`:
   `RoofPrismBuilder::roof(face, ridge_angle_deg)` (ridge in the extrusion
   mid-plane along the face's long direction, 90° default, settable), `amici_roof`,
   `amici_roof_at`, `amici_roof_in`, `roof_pentaprism(_in)`, `RoofedFace` roles.
   Tests (`tests/roof_prism.rs`, 9) against an independent vector-Snell/Householder
   oracle: Amici 90° by two TIRs at 60° (18.8° inside critical), half turn in and
   out of plane, det +1 vs −1 for the plain prism, full 3×3 map ≤6.7e-16, ridge
   error 1′/10″/30″ vs `2√2·n·ε` (≤6.5e-8 rel) and vs textbook `6nε` (ratio
   0.471405 = √2/3), watertight + Euler + per-solid corner counts, volume by
   divergence vs closed form, 10⁵ interior rays each meeting exactly one face, both
   ledgers closed. `tests/roof_polarization.rs` (3): per-face TIR retardance vs
   Fresnel at 1e-12 (139° per face), chain lossless/no diattenuation, uncoated roof
   leaves a linear image elliptical (S₃/S₀ = 0.352) → P-coatings; ridge-edge
   diffraction documented out of scope.

3. Python: `Pentaprism`, `RoofPrism`, `PrismSection.pentaprism`, `amici_roof`,
   `roof_pentaprism`; both new classes are scenes for `Tracer`/`BeamTracer`/`Eyebox`.
   `__init__.py`, `_taffeta.pyi`, `CHANGELOG.md`, `render_api_reference.py`
   (188/188 names), `tests/test_roof_pentaprism.py` (7 tests).

4. Docs: `docs/roof-pentaprism-report.md` (target vs measured table with test names,
   the printed ridge-error numbers, problems found, limitations) and a
   "Roof prisms and the pentaprism (done 2026-12-15)" entry in
   `docs/plan-2026-12.md`.

Gate run on this tree: `cargo fmt --all -- --check` clean; `cargo test --workspace`
106 binaries / 1189 tests, 0 failed; `cargo clippy --workspace --all-targets -- -D
warnings` clean; `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` clean;
`cargo check -p taffeta-py` clean; wheel built with maturin, installed, `pytest`
129 passed, `mypy --strict` clean, API reference 188/188.

Limitations stated in the report: ridge-edge diffraction out of scope, convex
solids only, the Amici's out-of-plane map is a half turn (`acos(2(k·ê)²−1)`) rather
than a flat 90°, uncoated roofs retard (73° net) and no P-coating stack is bound to
a roof face automatically. One core quirk noted, not worked around:
`PolarizedTraceResult::field` for a state whose last resolved surface is a TIR
reports the evanescent branch (non-transverse pair); the roof polarization tests
read per-step fields from the delivered path instead.

