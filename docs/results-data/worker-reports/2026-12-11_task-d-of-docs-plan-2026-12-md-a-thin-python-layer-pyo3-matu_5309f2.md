# Task D of docs/plan-2026-12.md: a thin Python layer (PyO3 + maturin) over the...

Task `task_a4a0ff5309f2`, first message 2026-12-11. Exported from the Orca inbox.

## worker_done: Phase D done: taffeta-py wheel builds, installs, tests green, CI and bench parity

2026-12-11T13:40:56Z · from `term_68f4528d-3320-4da4-825c-2cb23c9db6f8` to `run:run_50cc0fa66d3a`

Built Phase D as `crates/taffeta-py`: a PyO3 0.30 / maturin cdylib that re-exports the six engine modules with no added physics (83 names), with a hand-written `_taffeta.pyi` + `py.typed`, 38 pytest tests and `mypy --strict` clean, plus `crates/taffeta-py` in `members` and the seven Rust crates in `default-members`, and `.github/workflows/python-wheels.yml` (manylinux_2_28 x86-64/aarch64, macOS universal2, Windows x64; artefacts only, no PyPI token, no publish step).

Found: the abi3 `taffeta-0.1.0-cp310-abi3-win_amd64.whl` installs into a clean venv and passes all 38 tests, `cargo test --workspace` is green and builds nothing for the crate (it has no test target, confirmed via `--message-format=json`), `PYO3_NO_PYTHON=1 PYO3_PYTHON=/nonexistent cargo build -p taffeta-py --release` produces `_taffeta.dll` with no interpreter, and the 50 000-ray bench against the `fresnel_slab` cost test puts the Python engine call at 0.90–0.98× the Rust time and the whole call, conversion included, at 0.98–1.02×; `taffeta` is unclaimed on PyPI (JSON API and simple index both 404).

Left: nothing committed or published, as scoped; v0.2 wants `Coating`-on-face wiring for a polarized waveguide trace, per-edge `WallBehaviour`, `Eyebox` Stokes map arrays, MTF/PSF, `LayerStack.reflectance_at`, and trace path records.

