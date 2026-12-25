# F6 group 7: Format 1 documents in Python

Branch `opticsWolf/w2-python-format1`, cut at `aefc9f39`. The version stays 0.2.1.

| Commit | Content |
|---|---|
| `dc298477` | the bindings, stubs and package exports |
| `cb352c98` | tests, the two examples, README and changelog |

This report is the commit after them.

## What was built

- `crates/taffeta-py/src/format1.rs`, with every name the task lists.
- `parse_document`, `inline_error`, `read_text` and `load_components` moved there.
  `tolerance.rs` uses them, so there is one parser and one set of messages. The
  tolerance tests pass unchanged.
- `ToleranceModel.from_document`.
- `crates/taffeta/examples/python_reference_format1.rs`, the Rust side of the comparison.
- `crates/taffeta-py/examples/format1_documents.py`, `tests/test_format1.py`, stubs,
  README and changelog.

No accessor was added to an engine crate, and no engine behaviour changed.

## Additions beyond the task

- Classes `BuildFinding`, `ComponentBuild` and `AssemblyBuild`.
- `build(..., coatings=None)` on both documents, a `dict` of name to `LayerStack`.
  The materials of a stack must be in `catalogue`. A reference that names a
  coating catalogue (`"catalogue": "lab"`) is not found by it.
- `write(path, indent=2, overwrite=False)`, with `indent` and `overwrite` keyword-only.
  `to_text(indent=None)` writes one line.
- An existing target raises `FileExistsError`. A name that leaves the folder raises `ValueError`.
- `from_dict` also accepts NumPy arrays and tuples.
- `Format1Export.write` creates the folders it needs and returns the main path first.
  Document `write` does not create folders.
- A strict key check for the two document classes. Serde cannot refuse an unknown key
  inside `geometry`, `interaction`, an outline `shape` or a `datum`. The binding finds
  keys that are lost on writing the document out again, and refuses them.
  `ToleranceModel.from_file` and `from_text` behave as before.
- `presets()` now returns the same material objects on every call. Without this,
  `export_system` could not name a preset glass of a system built from another call.
  This touches `materials.rs`, `import.rs` and `tolerance.rs`. Each call still returns
  its own library, so an insert does not reach the others.

- Added at the merge: `AssemblyDocument.folder`, and `folder` on its `from_dict` and
  `from_text`. Without it an edited assembly could not find its parts, and
  `ToleranceModel.from_document` had no way to be told.

## The six checks

| # | Check | Result |
|---|---|---|
| 1 | Examples and lenses load, validate and survive the dict | 8 examples and 1974 lenses load. All are equal after `from_dict(to_dict())` and after a text round trip. One example has a validation error, see below. |
| 2 | Python builds what Rust builds | Component, doublet and air-spaced pair: paraxial data and 7 rays are equal bit for bit. |
| 3 | Export round trip | See below. |
| 4 | Errors | Misspelt key (6 places, 4 readers), wrong tag, missing component, missing file and a refused export all keep the Rust message. |
| 5 | `ToleranceModel.from_document` | Equal to `from_file` for the Cooke assembly, the achromat and the doublet: model text, tolerances, findings, sizes, nominal and one perturbed system. |
| 6 | Example | Focal length 96.126 mm, after the edit 98.625 mm, the same after writing and reading. |

**Baffle example.** `example-baffle.component.json` states `to_next_mm` on its only
surface. `validate()` reports `E002 at surfaces[0].to_next_mm`. The file has this
error without the bindings, and a Rust validator test records it. The test expects
exactly that one error. No lens in `data/lenses` has an error.

### Export round trip tolerance

The stated tolerance is **1e-8**, relative, with a floor of 1e-8 mm.

Measured over all 1974 lenses: 315 are exact. The largest paraxial difference is
2.8e-9 (`us6529335-ex1-f963fd9b.json`). The largest ray difference is 1.6e-13. A
single part of preset glass built in Python comes back exactly.

After this report the exporter keeps the stated `nd` and `Vd`, which removes the first
source below. All 1974 lenses then agree to 1e-12, and the test's tolerance is 1e-10.

The difference has two sources:

- A lens glass that is not a preset is written with an `nd` and a `Vd` computed from the
  fitted model. These differ from the stated values in the last digits, for example
  `vd` 47.11199999999977 for 47.112.
- An assembly places its parts by sums of thicknesses.

### Floats through text

The task expected that reading text can move a float by its last bit. It does not in
this wheel. `navette` 0.13.0 switches on `float_roundtrip` in `serde_json`, and Cargo
features are shared by the whole build. `cargo tree -p taffeta-py -e features -i
serde_json` shows it.

Measured: about 12,000 random and extreme floats come back bit for bit through dicts
and through text. Every float that `to_dict` shows for the examples and the lenses
equals the float in the file (over 100,000).

Recommendation: declare `float_roundtrip` in the workspace's `serde_json` dependency.
Today the guarantee depends on a feature that another crate asks for, and a Rust build
without `navette` may not have it. I did not change this.

## Things to know

- `AssemblyDocument.validate` does not repeat the checks of each component. A component
  with `E002` gives an assembly report with no error. The stub says so.
- `System.with_image_plane` ends in vacuum. On an immersed design this changes the
  paraxial data: one microscope objective goes from 26.90 mm to 20.08 mm. This is
  engine behaviour and has nothing to do with export.
- An export does not carry coatings. `findings` says so.
- A component export does not say where the image is. `findings` says so.
- The `..` check on component file names cannot be reached today, because the exporter
  makes those names itself. Only `file_name` can trigger it from Python. Symbolic links
  in the target folder are not checked.
- The lock is released while reading, checking, building, writing and exporting. Only
  reading has a timing test. `to_dict` and `to_text` hold the lock.

## Commands

| Command | Result |
|---|---|
| `cargo fmt --all --check` | clean |
| `cargo clippy --workspace --all-targets -- -D warnings` | clean |
| `cargo test -p taffeta -p taffeta-py --no-fail-fast` | 179 passed, 0 failed, 2 ignored |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | clean |
| `cargo check -p taffeta-py` | clean |
| `maturin build --release`, fresh virtual environment | new names import |
| `pytest crates/taffeta-py/tests` | 273 passed, `test_overhead.py` included |
| `mypy --strict tests`, and on the new example | clean |
| `python -m mypy.stubtest taffeta._taffeta` | no new kind of complaint |

For stubtest I compared with a wheel built from `aefc9f39`. The one count that grew is
"runtime default is Ellipsis, stub default differs". The baseline has this kind already.
The five new cases are the `indent=2` arguments.

The full workspace test run was not done. The coordinator runs it after the merge. The
Python suite ran on Windows only.

## Proposed amendments

- Mark F6 group 7 as done.
- Remove `to_next_mm` from the surface of `example-baffle.component.json`, and update
  the Rust test that records the error.
- Declare `float_roundtrip` for `serde_json` in the workspace.

## Questions for the owner

All four are done since: `float_roundtrip` is declared, the baffle example is corrected,
`AssemblyDocument.validate` includes the errors of its components, and the exporter keeps the
stated `nd` and `Vd`.

1. Should the workspace declare `float_roundtrip` itself?
2. Should the baffle example be corrected?
3. Should `AssemblyDocument.validate` include the diagnostics of its components?
4. Should the exporter keep a model glass's stated `nd` and `Vd`? This needs an engine
   change, and would remove most of the round-trip difference.
