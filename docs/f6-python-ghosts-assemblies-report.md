# F6 groups 4, 5 and 6: Python bindings for ghosts, hero footprints and assemblies

Branch `opticsWolf/w2-python-ghosts`, from `45187527`. Version stays 0.2.1.

## What was built

| Group | Python | Source | Commit |
|---|---|---|---|
| 4, ghosts | `GhostOptions`, `GhostScreen`, `GhostAnalysis`, their result classes, `ghost_system` | `taffeta-py/src/ghost.rs` | `f76367c6` |
| 5, hero footprints | `HeroTraceBatch.detector_footprints`, `HeroFootprints`, `Eyebox.irradiance_map_hero_differentials` | `taffeta-py/src/hero_footprints.rs`, two methods in `waveguide.rs` | `d1f9f677` |
| 6, assemblies | `AssemblyBuilder`, `Joint`, `FaceRef`, `Assembly`, `AssembledPart`, `PolyhedronBuilder`, `Polyhedron`, `HalfSpace` | `taffeta-py/src/assembly.rs` | `3b20549c` |

`Tracer` and `Eyebox` now also take an `Assembly` and a `Polyhedron`.

No Rust engine crate changed, and no engine accessor was added. Inside
`taffeta-py`, `Prism`, `Pentaprism` and `RoofPrism` gained a crate-private
`engine()` method.

Choices that go a little past the list:

- `PolyhedronBuilder` is bound too. The task asks for solids, and Python had no
  way to make one.
- `Assembly.surface_name` reads the name of a surface in the built scene.
- Parts may be a `Pentaprism` or a `RoofPrism`, not only a `Prism` or `Polyhedron`.
- The assembly example is the catalogue's 50:50 beamsplitter cube.

## Acceptance checks

The Rust side is one example, `crates/taffeta/examples/python_bindings_reference.rs`.
The tests run it and compare every value for equality, with no tolerance.

| Check | Ghosts | Hero footprints | Assemblies |
|---|---|---|---|
| Arrays are NumPy | screen arrays | `du`, `dv`, `folded`, `valid` | trace and eyebox arrays, as before |
| Another thread runs during a long call | tested | tested | tested on a trace through an assembly |
| Equal to Rust | 1580 floats printed: triplet, Cooke, inner focus, screen | 47020 floats printed: split, terminate, polarized, roulette | 9488 floats printed: cube, air gap, cemented solid |
| Errors keep the Rust message | `SeqError` for mirrors, gratings and the other refusals | `WaveguideError` | `ValueError` |
| Tests | `test_ghost.py`, 12 | `test_hero_footprints.py`, 7 | `test_assembly.py`, 8 |
| Example | `ghost_analysis.py` | `hero_footprints.py` | `beamsplitter_cube.py` |
| Changelog and README | yes | yes | yes |

The float counts are what the Rust program prints. The tests compare them all,
plus the integers, names and flags.

- `mypy --strict tests` is clean, and so are the three new examples.
- `stubtest`: 710 errors on a wheel from `45187527`, 778 on this branch. All new
  ones are of kinds the baseline already has (`disjoint_base`, and `__new__`
  against `__init__`).
- No hero roulette number is written down in a test.
- The ghost docstrings say that the screen is second order and on axis, and that
  `field` moves the traced rays only.
- The assembly cube traced in Python equals the catalogue's `beamsplitter_cube`
  traced in Rust: surface names, parts, ledger columns and recorded paths.

## Commands

The wheel was built with maturin into `target/venv`.

| Command | Result |
|---|---|
| `pytest crates/taffeta-py/tests` | 186 passed, `test_overhead.py` included. No rerun was needed |
| `mypy --strict tests` | 24 source files, no issues |
| `mypy --strict` on the three new examples | 3 source files, no issues |
| `python -m mypy.stubtest taffeta._taffeta` | see above |
| `cargo fmt --all --check` | clean |
| `cargo clippy --workspace --all-targets -- -D warnings` | clean |
| `cargo test -p taffeta -p taffeta-py --no-fail-fast` | 17 suites, 179 passed, 0 failed, 1 ignored |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | clean |
| `cargo check -p taffeta-py` | clean |

The viewer check was not run. No public API of an engine crate changed.

## Limits

- The thread tests show that the lock is released. They are not timings.
- Joints check declared faces only, as in Rust. Overlaps elsewhere are not found.

## Proposed amendments

For `docs/followup-plan-0.2.x.md`, F6:

- Mark items 4, 5 and 6 as done, and link this report.
- Item 7, general Format 1 reading and writing, is still open.
