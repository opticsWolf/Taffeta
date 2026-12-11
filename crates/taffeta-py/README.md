# taffeta-py

Python bindings for Taffeta, built with [PyO3](https://pyo3.rs) and
[maturin](https://maturin.rs), released as their own wheel.

The layer is thin on purpose: it wraps the types the engine crates already
export and adds no physics. A sequential system built here is the
`taffeta_seq::SequentialSystem` the Rust tests pin, and a trace here is the same
`taffeta::seq::trace::trace` call, so the numbers agree because they are the same
numbers.

```python
import taffeta

catalogue = taffeta.presets()
imported = taffeta.load_zmx("cooke_triplet_f4_5.zmx", catalogue)
paraxial = imported.system.resolve().paraxial(587.5618)
print(paraxial.efl_mm)      # 50.0213… mm
print(imported.report)      # one line per approximation
```

## Layout

| Path | What it is |
|---|---|
| `Cargo.toml` | the `cdylib` crate: `taffeta`, `pyo3` (abi3-py310), `numpy` |
| `pyproject.toml` | the maturin build: `python-source`, `module-name`, licence files |
| `src/` | the binding: `materials`, `sequential`, `import`, `waveguide`, `coatings`, `studies` |
| `python/taffeta/` | the package: `__init__.py`, `_taffeta.pyi` and `py.typed` |
| `tests/` | pytest, run against a built wheel |

`LICENSE-MIT`, `LICENSE-APACHE` and `NOTICE.md` are byte-identical copies of the
workspace's own, kept here because maturin refuses a `..` in a licence path and
the wheel has to carry them. They are refreshed with

```sh
cp ../../LICENSE-MIT ../../LICENSE-APACHE ../../NOTICE.md .
```

from this directory; the workspace's copies are the source of truth.

The compiled module is `taffeta._taffeta`; the package re-exports it.

## Building

Nothing here needs a Python toolchain for a Rust user. The crate is a workspace
member but *not* a default member, so

```sh
cargo build          # the seven Rust crates, no Python
cargo test           # the same
```

never touch it. It is built with maturin, from a virtual environment outside the
repository:

```sh
python -m venv ~/pyenvs/taffeta-py
~/pyenvs/taffeta-py/bin/pip install maturin pytest numpy mypy
~/pyenvs/taffeta-py/bin/maturin build --release -m crates/taffeta-py/Cargo.toml
~/pyenvs/taffeta-py/bin/pip install --force-reinstall target/wheels/taffeta-0.1.0-*.whl
```

`maturin develop` works the same way from inside this directory.

### Why `cargo test --workspace` needs no Python

`--workspace` reaches every member, this one included, and nothing on that path
needs an interpreter:

- `pyo3` carries `abi3-py310` and `extension-module`. The stable ABI means the
  crate can be built without finding an interpreter at all, and
  `extension-module` means `libpython` is not linked on any platform — there is
  nothing to link against a Python that is not installed.
- the lib target sets `test = false`, `doctest = false`, and the crate has no
  bins or examples, so `cargo test` has no test target to build for it. Asked
  with `--message-format=json`, `cargo test --workspace --no-run` emits no
  artefact for `taffeta-py` at all. The tests are Python, in `tests/`, and run
  under pytest against a built wheel.

`cargo build --workspace` and `cargo check --workspace` do compile it, to a
`cdylib` and to metadata respectively, and neither needs an interpreter either:
`PYO3_NO_PYTHON=1 PYO3_PYTHON=/nonexistent cargo build -p taffeta-py --release`
builds `_taffeta.dll` on a machine that has no Python at the path given. To
leave the crate out of a whole-workspace run, pass `--exclude taffeta-py`.

The one rule this crate does not inherit is `unsafe_code = "forbid"`: PyO3's
derive macros expand to `unsafe impl` blocks, so the lints are spelled out
rather than inherited.

## Tests

```sh
~/pyenvs/taffeta-py/bin/pytest crates/taffeta-py/tests
~/pyenvs/taffeta-py/bin/mypy --strict crates/taffeta-py/tests
```

They reproduce the numbers the Rust suite pins, through Python: the Cooke
triplet's EFL, the Optiland Cooke spot radii, all eighteen `.zmx` fixtures, a
waveguide energy ledger that closes, and the overhead of tracing 50 000 rays
from Python against the same trace in Rust.

## Versioning and naming

The wheel tracks the workspace version and is named `taffeta` on PyPI. Nothing
is published by this crate or by its workflow: `.github/workflows/python-wheels.yml`
builds `manylinux_2_28` x86-64 and aarch64, macOS `universal2` and Windows x64
wheels on a `py-v*` tag or on demand, uploads them as workflow artefacts, and
stops there. It holds no PyPI token, and publishing will be a separate, manual
workflow.
