# T5 Python tolerancing report (0.2.x, F6 group 1)

- Date: 2026-12-24
- Base commit: `8405a854`
- Scope: `docs/followup-plan-0.2.x.md`, F6 group 1. Bindings only; the Rust
  `tolerance` module is unchanged, and no accessor had to be added to it.

## 1. Result

Python can read the ISO 10110 tolerances of a Format 1 document, rank them, and
run the Monte Carlo with yields and intervals.

- 11,265 floats from three models equal Rust bit for bit.
- 4096 trials with the best-focus compensator give a yield of 0.7798
  [0.7668, 0.7922] with a standard error of 0.0027. That is the value in the
  T2 to T4 report.
- **One assumption of the task did not hold.** Python could not load any Format 1
  document before this change. `ToleranceModel.from_file` and `from_text` are the
  first readers. They follow `load_zmx` and `load_zmx_text`.

## 2. API

| Python | Rust |
|---|---|
| `ToleranceModel.from_file`, `from_text` | `ToleranceModel::from_component`, `from_assembly` |
| `.tolerances()`, `.findings()`, `.build_findings()`, `.nominal`, `.scaled()`, `.system()` | the same |
| `Tolerance`, `ToleranceFinding` (`kind`, `path`, `detail`) | `Tolerance`; `ToleranceFinding` and `document::Finding` |
| `ToleranceOptions`, `Distribution`, `IrregularityModel`, `CenteringSampling`, `MeltCorrelation`, `PowerRule` | the same |
| `Metric`, `MetricRays`, `Measured`, `Evaluation` | the same |
| `BackFocus.paraxial`, `BackFocus.best`, `NoCompensation` | the same |
| `Evaluation.compensate(nominal, build)` | `Compensator::compensate` |
| `SensitivityReport`, `Sensitivity`, `RssPrediction` | the same |
| `MonteCarlo`, `Requirement`, `MonteCarloResult`, `MetricSummary`, `Yield`, `Interval`, `Trial` | the same |
| `MonteCarlo.trial(model, index)` | `MonteCarlo::prepare`, then `MonteCarloRun::trial` |

Choices that differ from Rust:

- **Findings.** The `repr` of the model and of every Monte Carlo result gives
  their number, and `str(model)` lists them.
- **Compensator.** `Evaluation` has no default for it. In Rust, `Evaluation::new`
  takes a wavelength and refocuses paraxially. In Python a missing argument could
  be read as "no compensation", and the choice moves the triplet's yield from 0.007 to 0.78.
- **Failed builds.** They are NaN in `values`, `adjustments_mm` and
  `transmitted`. `measurable` and `failures()` name them.
- **Index errors.** A metric or trial that does not exist is an `IndexError`. The
  Rust functions panic or wrap around there.
- **Exceptions.** An unreadable document is a `FormatError` that names the file and
  the place. Every other refusal is a `TaffetaError` with the Rust message.

## 3. Checks

| Check | Measured |
|---|---|
| Equal to Rust: defaults, paraxial focus, 128 trials, 39 dimensions | 6069 floats equal |
| Equal to Rust: every option changed, best focus, pseudo-random, 32 trials | 3073 floats equal |
| Equal to Rust: all metrics, no compensation, 16 trials of which 6 fail | 2118 floats equal |
| Equal to Rust: trial 5 rebuilt and refocused | 5 floats equal |
| Other thread during a 1.19 s run | 134 ticks in its middle half |
| Other thread during a 0.70 s sensitivity pass | 98 ticks |
| Control: 0.41 s with the lock held on purpose | 0 ticks |
| `mypy --strict tests` | clean, 20 files |
| `stubtest` against the base wheel | the same kinds of complaint; 710 against 615 |

- **How equality is shown.** The new example
  `crates/taffeta/examples/tolerancing_reference.rs` prints every number as JSON.
  `test_tolerance.py` runs it with `cargo` at test time, on the same document and
  settings, and compares with `==`. Without `cargo` those four tests are skipped.
- **The coming change to `Sequence::Pseudo`.** The tests hold no Monte Carlo value
  as a constant. They use a Rust value computed at test time, or a property. The
  line expected from the example script is a sensitivity, which draws nothing.
- **`stubtest`.** The 95 extra complaints come from 25 new classes. Every wrapped
  class already causes the same ones: not marked `@final`, not marked
  `@disjoint_base`, and `__init__` where the runtime has `__new__`.

## 4. Changes outside `crates/taffeta-py`

- `crates/taffeta/examples/tolerancing_reference.rs` is new. It cannot be a target
  of `taffeta-py`: Cargo would then link the extension module without maturin's
  linker flags, which I expect to fail on macOS. I did not test that.
- `Cargo.lock` has one new line. `taffeta-py` now uses `serde_json`, which was
  already in the workspace.

Inside the crate, three existing files gained small helpers: the aiming-mode
names in `sequential.rs`, and access to the wrapped value in `analysis.rs` and
`coatings.rs`.

## 5. Not bound

| Left out | Why |
|---|---|
| Compensators written in Python | each trial would need the interpreter lock |
| `ToleranceModel::perturbations` | `SurfacePerturbation` has no Python type; `system(errors)` gives the build |
| `Tolerance::sample`, `wilson_interval`, `percentile_interval` | the run reports their results |
| `MonteCarloRun` | it borrows its model. `MonteCarlo.trial` prepares again, which repeats the sensitivity pass past 32 dimensions |
| Format 1 documents as objects, and their validator's diagnostics | not part of tolerancing. Edit the JSON with `json` and use `from_text` |
| Writing Format 1 from a system | `export_system` is not bound; a separate item |
| Restricting a supplied coating to a catalogue | a reference that names a catalogue does not find stacks from `ToleranceOptions(coatings=...)` |

A long run cannot be stopped with Ctrl-C until it returns. The other long calls
in the package behave the same way.

## 6. Commands

| Command | Result |
|---|---|
| `cargo fmt --all --check` | clean |
| `cargo clippy --workspace --all-targets -- -D warnings` | clean |
| `cargo check -p taffeta-py` | clean |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | clean |
| `cargo test -p taffeta -p taffeta-py --no-fail-fast` | 179 passed, 0 failed, 1 ignored |
| `pytest tests`, without the timing file | 153 passed, 15 of them new in `test_tolerance.py` |
| `pytest tests/test_overhead.py`, alone | 1 passed, 2 skipped |
| the 2 skipped tests again, alone | 2 skipped |
| `mypy --strict tests` | clean |

**The 5 % overhead gate was not measured.** Its two tests skip themselves when
their runs differ by more than 10 %. Other work was running on the machine, and
all 20 attempts were rejected. The spread was 48 to 91 % in the 16 whose output
I kept. This change does
not touch the waveguide tracer they time. Rerun them on a quiet machine.

Built with maturin in a fresh virtual environment under `target/`, on Windows
with Python 3.13. Linux, macOS and Python 3.10 were not run. The viewer was not
checked, because no public Rust API changed.

## 7. Proposed amendments

I did not edit these.

- **`docs/followup-plan-0.2.x.md`, F6:** mark group 1 as done and link this report.
  Add "read and write Format 1 documents" as a possible group of its own.
- **`docs/form-power-normal-report.md`, Limits:** the option now has a Python
  binding.
- **`docs/results.md`:** add these rows.

| Quantity | Value | Tolerance | Test |
|---|---|---|---|
| Python tolerancing against Rust | 11,265 floats | equal | `test_tolerance.py`, the four `..._equal_rust` tests |
| Cooke yield from Python, 4096 trials | 0.7798 [0.7668, 0.7922] | interval | run by hand |
