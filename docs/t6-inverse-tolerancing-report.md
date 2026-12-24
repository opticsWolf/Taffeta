# T6 inverse tolerancing report (0.2.x, F8)

- Date: 2026-12-24
- Base commit: `cc5b3540`, branch `opticsWolf/w3-inverse-tolerancing`
- Scope: `docs/followup-plan-0.2.x.md`, F8. A new module
  `taffeta::tolerance::inverse`, its Python binding, and one example for each.

## 1. Result

`InverseTolerancing` takes a Format 1 document, limits on its metrics and a yield.
It returns the document with standard tolerance values written in, and the Monte
Carlo run that confirms them.

For the Cooke triplet of the Python examples, with limits of 0.15 waves on axis
and 0.26 waves at 5°, best axial focus and a required yield of 0.9:

- The budget is found in 3 runs of 1024 trials, in 3.96 s on 32 threads.
- Its yield is 0.9199 [0.9017, 0.9350]. With 16 other seeds the yield is 0.9102 to
  0.9375. None is below the target.
- The written document gives the confirming run again, bit for bit.

The triplet's nominal errors are 0.1402 and 0.2390 waves, so the limits leave
about 7 and 9 % for all tolerances.

## 2. How it works

### One path from loose to tight

A tolerance `t` costs `weight · reference / t`. Its effect on the metric at the
90 % point grows with `t²`. Every step to the next tighter standard value
therefore has a gain and a price. All steps of all tolerances are sorted by gain
per price. This order is a path of budgets, from the loosest to the tightest.

The path depends on the design, the metrics, the compensator, the rules and the
cost weights. It does not depend on the limits, the yield or the seed.

### First pass

The sensitivities give a mean and a variance of each metric at every place on the
path. The metric is taken as normal, which gives an expected yield. The first
pass picks the first place where that yield is high enough.

### Second pass

The search uses the existing `MonteCarlo`. It has no sampling of its own.

1. It runs the tightest budget first. If that fails, nothing on the path can help.
2. It runs the place of the first pass. If this fails, it goes tighter until a
   budget passes. If it passes, it goes looser while budgets pass.

This differs from the plan, which tightens the largest contributor. Here the next
step is the one with the best gain for its cost, in a fixed order. The largest
contributor would depend on the target, and then a looser target could give a
tighter value somewhere.

### The model of the first pass

An RMS wavefront or spot grows like `√(a² + b²)`, not linearly. The first pass
works on the square of RMS metrics and of the boresight. The curvature of the
sensitivities gives the mean shift. Focal length, back focus and MTF stay on their
own scale.

I compared four models with the Monte Carlo, for three metrics (wavefront on axis
and at 5°, spot at 5°) at five places on the path. The error is that of the change
from nominal to the 90 % point, as an RMS over the 15 cases:

| Model | Error |
|---|---|
| linear RSS | 0.329 |
| with the mean shift from the curvature | 0.127 |
| the same on the square of the metric | 0.126 |
| the same, and errors of one symmetry add as amplitudes | **0.044** |

The last one is used. Its extra term covers the spread of squared aberrations:
tilts and decenters make coma, irregularity makes astigmatism, and the rest is
round. On the Cooke ladder of section 5 the first pass is at most 4 places of 117
from the result, and at most one place in 16 of the 19 reached cases.

A wrong prediction costs runs, not correctness. Only a Monte Carlo run can accept a
budget.

### When a budget passes

It passes when the **lower end of the 95 % Wilson interval** of the yield reaches
the required yield. With 1024 trials and a yield of 0.9 this needs 940 passing
builds, 91.8 %. `MonteCarlo::confidence` changes the 95 %.

The price is a slightly tighter budget. Against accepting the bare estimate:

| Trials a round | Place, lower end | Place, bare estimate | Cost, lower end | Cost, bare estimate |
|---|---|---|---|---|
| 256 | 40 | 37 | 31.3 | 29.1 |
| 1024 | 39 | 36 | 30.6 | 28.6 |
| 4096 | 38 | 37 | 29.6 | 29.1 |

So 1024 trials cost about 7 % more than the bare estimate, and 4096 about 2 %.

The interval treats trials as independent. Sobol points usually do better, so the
rule is on the safe side. The search also stops at the first place that passes, or
at the last one that does. That choice favours lucky runs a little. The other seeds
in section 5 show no harm from it.

### Why a looser target never tightens anything

"Looser" means looser limits or a lower yield, with everything else equal.

1. All budgets lie on one path, and each place is at least as tight as the one
   before, **for every single tolerance**.
2. The first pass starts a looser target at the same place or earlier.
3. The builds at one place are the same for every target. A place that passes a
   target therefore passes every looser one.
4. From this, the walk ends no later. A unit test checks it for every pair of pass
   patterns on a path of 6 places, every pair of starts and every limit on rounds.

It holds for unreachable and unfinished results too. It does not hold when the
seed, the trials or the rules change as well.

## 3. API

| Rust | Python |
|---|---|
| `Design::Component`, `Design::from_assembly` | `ComponentDocument`, `AssemblyDocument` with `components` |
| `InverseTolerancing::new(run, required_yield)`, `max_rounds`, `max_trials` | the same as keywords |
| `.with_kind(kind, rule)`, `.with_callout(path, rule)` | `kinds={...}`, `callouts={...}` |
| `BudgetRule::between`, `fixed`, `leave_out`, `with_cost` | `BudgetRule(loosest, tightest, cost=)`, `.fixed`, `.leave_out` |
| `.solve(&design, &catalogue, &options)` | `.solve(document, catalogue, options, components)` |
| `ToleranceBudget`, `BudgetEntry`, `BudgetRound` | the same |
| `ToleranceBudget::design` | `.document` and `.components`; `.model` is the model of both |
| `BudgetOutcome` | `.outcome`, a string, and `.is_reached`, `.is_unreachable`, `.is_unfinished` |
| `STANDARD_VALUES`, `standard_values(kind)` | `standard_values()`, a `dict` |

- **Defaults.** Cost weight 1 for every tolerance, 64 rounds, no limit on all
  trials. At least 2 rounds are needed.
- **Radius and rotationally symmetric irregularity** join only when the document
  states one or a rule asks for it. A radius replaces the power of its surface.
- **Shared values.** A part used twice has one budget. With
  `MeltCorrelation::PerGlass` all parts from one melt share theirs.
- **Python, components on disk.** An assembly that names its parts returns them in
  `budget.components`, and the returned document has no folder. Otherwise the old
  files would be read again without the budget.

Small changes to existing Rust code: `ToleranceFindingKind` has a new variant
`NotBudgeted`, `Requirement` implements `Display`, and three helpers became
visible inside the crate. The enum is public and not `non_exhaustive`, so a
`match` without a wildcard outside this repository needs a new arm. Existing
results do not change.

## 4. Standard values

All are in one table, `tolerance/inverse/ladder.rs`, each row with its source.

| Kind | Values, loosest first | Default range | Reference | Source |
|---|---|---|---|---|
| Radius, mm | 10, 5, 3, 2, 1, 0.5, 0.3, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005 | 10 to 0.005, and at most 2 % of the radius | 0.1 | workshop convention |
| Power, fringes | 10, 5, 3, 2, 1, 0.5, 0.3, 0.2, 0.1 | 5 to 0.2 | 3 | workshop convention |
| Irregularity and its round part, fringes | 2, 1, 0.5, 0.3, 0.2, 0.1, 0.05 | 1 to 0.1 | 0.5 | workshop convention |
| Surface tilt, arcmin | 10, 5, 3, 2, 1, 0.5, 0.3, 0.2 | 5 to 0.3 | 1 | workshop convention |
| Decenter, mm | 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005 | 0.1 to 0.005 | 0.02 | workshop convention |
| Thickness, mm | 0.5, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005 | 0.2 to 0.01 | 0.05 | workshop convention |
| Index | 0.002, 0.001, 0.0005, 0.0003, 0.0002, 0.0001 | 0.0005 to 0.0002 | 0.0005 | SCHOTT steps 3, 2, 1, 0.5 for the last four |
| Abbe number, % | 0.8, 0.5, 0.3, 0.2, 0.1 | 0.5 to 0.2 | 0.5 | SCHOTT steps 3, 2, 1, 0.5 for the last four |

- "Workshop convention" is a 1-2-3-5 series. I did not find it in a standard and do
  not claim one.
- The SCHOTT steps were checked against the SCHOTT optical glass catalogue.
- 0.002, 0.001 and 0.8 % are ISO 12123 steps as secondary sources quote them.
  **I could not read ISO 12123 or ISO 10110-11.**
- The default ranges and reference values are my choices.

## 5. Checks

"Limit" below is a factor on both nominal errors of the triplet, unless it says
otherwise.

**1. Independent forward runs.** The example's limits, 1024 trials, seeds 101 to
116. The budgets were found with seed 1.

| Required | Budget's yield | Yields with the other seeds, in order | Lowest | Below target |
|---|---|---|---|---|
| 0.80 | 0.8271 [0.8028, 0.8491] | 0.8145 0.8311 0.8066 0.8174 0.8145 0.8193 0.8301 0.8301 0.8203 0.8145 0.8125 0.8301 0.8125 0.8301 0.8389 0.8252 | 0.8066 | 0 of 16 |
| 0.90 | 0.9199 [0.9017, 0.9350] | 0.9355 0.9258 0.9219 0.9102 0.9170 0.9375 0.9209 0.9189 0.9297 0.9209 0.9268 0.9248 0.9268 0.9287 0.9277 0.9180 | 0.9102 | 0 of 16 |
| 0.95 | 0.9717 [0.9596, 0.9802] | 0.9668 0.9688 0.9697 0.9658 0.9658 0.9746 0.9736 0.9629 0.9629 0.9668 0.9688 0.9551 0.9688 0.9688 0.9678 0.9639 | 0.9551 | 0 of 16 |

The integration test does the same with a paraxial focus, limit 1.05, target 0.9,
512 trials and seeds 100 to 109: 0.9434 0.9414 0.9375 0.9355 0.9395 0.9375 0.9473
0.9434 0.9336 0.9336.

**2. Ladder of targets.** Eleven limits at two yields, best focus, 1024 trials.
"Place" is on the path of 117 steps.

| Limit | Place at 0.8 | First pass | Yield | Place at 0.95 | First pass | Yield |
|---|---|---|---|---|---|---|
| 1.01 | unreachable | – | 0.6211 | unreachable | – | 0.6211 |
| 1.03 | 67 | 68 | 0.8252 | unreachable | – | 0.9170 |
| 1.04 | 54 | 54 | 0.8359 | 87 | 87 | 0.9668 |
| 1.05 | 49 | 48 | 0.8545 | 69 | 70 | 0.9648 |
| 1.07 | 35 | 35 | 0.8398 | 52 | 52 | 0.9717 |
| 1.10 | 29 | 28 | 0.8359 | 40 | 39 | 0.9658 |
| 1.15 | 19 | 18 | 0.8564 | 30 | 27 | 0.9854 |
| 1.20 | 13 | 13 | 0.8311 | 23 | 19 | 0.9736 |
| 1.30 | 8 | 8 | 0.8252 | 13 | 12 | 0.9697 |
| 1.50 | 2 | 3 | 0.8467 | 7 | 5 | 0.9766 |
| 1.80 | 0 | 1 | 0.8516 | 2 | 2 | 0.9785 |

No tolerance is tighter than at the target before, in any row. A test repeats this
with nine limits at 0.95 and 0.7, also between the two yields, and a second one
with a limit of 2 rounds.

**3. Results that miss the target.** Each has its own outcome and reason:

| Outcome | Case | Evidence |
|---|---|---|
| `NominalMisses` | focal length at most 10 mm | it is 86.82 mm without any error |
| `TightestMisses` | focal length ±0.001 mm, yield 0.9 | 0.0586 [0.0458, 0.0747] at the tightest values |
| `TooFewTrials` | 64 trials, yield 0.99 | 64 passes of 64 could not show it |
| `OutOfRounds` | ±0.05 mm, 64 trials, 2 rounds | the tightest values pass; with more rounds it is reached |
| `OutOfTrials` | the same, 129 trials in all | the same |

The first two mean "out of reach", the last three "no answer yet". The result then
holds the best budget found: the tightest one, or the place where the walk stopped.

"Out of reach" means with the allowed ranges. Wider ranges can change it.

**4. Worked out by hand.** A singlet, its focal length, and only two tolerances:
the power of one surface and the index. The test derives both sensitivities from
the thick-lens formula and orders the steps itself. Three cost ratios (1:1, 8:1,
1:8) at three limits (±0.05, ±0.1, ±0.2 mm) give 9 of 9 equal pairs. The shares
agree within 0.01.

**5. The document.** It validates without errors, is equal after writing and
reading, and its forward run equals the confirming run in every trial. The drawing
values are those of the result.

**6. Cost weights.** On the triplet, every fourth tolerance with an effect, at
weights 0.1, 1, 3 and 30 with 128 trials: raising the weight never tightens it.

This one is **not a proof**. A higher weight moves the tolerance's own steps later
and leaves the rest in order. The result could still differ if a tighter budget
failed where a looser one passes, through the noise of the run. All budgets use
the same random numbers, which makes that rare. I saw no case.

**7. Threads.** With 1, 3 and all 32 threads the entries, the rounds, the
confirming run and the document are equal.

**8. Time.** Full solve of the example (3 rounds, 3072 trials and two sensitivity
passes), AMD Ryzen 9 5950X, 16 cores, 32 threads, release build:

| Threads | Three runs, s | Median | Load before |
|---|---|---|---|
| 32 | 3.92, 3.96, 3.98 | **3.96** | 0 % |
| 1 | 53.75, 52.63, 57.09 | 53.75 | 7 % |

The load is one reading of the processor time just before each set. The machine is
shared, so I cannot rule out other work during the runs.

**Python.** The document of the Python solve equals the one that the Rust example
writes, float for float, and so does the reason. Rules, outcomes, named components
and errors have tests of their own.

## 6. Limits

- **Mounts and air gaps are not simulated.** Format 1 has no tolerances for them
  here. Every assembly budget says so in a finding.
- **A tolerance that no metric sees** stays at its loosest value, with a finding.
  In the example these are the Abbe numbers, because both metrics use one wavelength.
- **Costs are a simple model.** Real prices depend on the shop, the size and the
  glass. The default weights of 1 mean that the reference values cost the same.
- **The path is best by the model, not proven to be the cheapest budget.** The gain
  per cost is measured at one set of values.
- **Limits of the tolerance model** apply unchanged, for example the parabolic
  power rule.

## 7. Commands

| Command | Result |
|---|---|
| `cargo fmt --all --check` | clean |
| `cargo clippy --workspace --all-targets -- -D warnings` | clean, after one lint in a new test was fixed |
| `cargo test -p taffeta -p taffeta-py --no-fail-fast` | 195 passed, 0 failed, 2 ignored |
| `cargo test -p taffeta --lib`, again after that lint fix | 36 passed |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | clean |
| `cargo check -p taffeta-py` | clean |
| `cargo check --workspace --locked` in `viewer/` | clean |
| `pytest tests`, without the timing file | 279 passed; 8 of them are new |
| `pytest tests/test_overhead.py`, alone | 3 passed |
| `mypy --strict tests` and the new example | clean, 29 files |
| `docs/render_api_reference.py` | 278 names, 278 definitions |
| `python -m mypy.stubtest taffeta._taffeta` | 928 complaints; on the new classes I saw only the kinds the others have |
| the README's Tolerancing code | runs |

`cargo test --workspace` was not run. The other Rust crates are unchanged and do not
depend on `taffeta`. The new Rust tests take 90 to 130 s for each of their two test
binaries in a debug build on a busy machine.

The wheel was built with maturin into a new virtual environment under `target/`, on
Windows with Python 3.13. Linux, macOS and Python 3.10 were not run.

To repeat the measurements:

```sh
cargo run --release -p taffeta --example inverse_tolerancing -- --seeds    # check 1
cargo run --release -p taffeta --example inverse_tolerancing -- --ladder   # check 2
cargo run --release -p taffeta --example inverse_tolerancing -- --margin   # section 2
cargo run --release -p taffeta --example inverse_tolerancing -- --timing   # check 8
cargo test --release -p taffeta --lib squared_scale -- --nocapture         # the models
```

In a debug build the comparison of the models tries 3 places with 256 trials
instead of 5 with 512, to keep the test suite short.

## 8. Proposed amendments

I did not edit these.

- **`docs/followup-plan-0.2.x.md`, F8:** mark as done and link this report. "Tighten
  the largest contributor" is now "take the step with the best gain for its cost, in
  an order that does not depend on the target".
- **`docs/plan-2026-12.md`, T6:** the first pass uses the squared scale for RMS
  metrics, not a linear RSS. The cost defaults are not taken from ISO 10110 classes.
- **`docs/implementation-plan-0.2.0.md`, A6, T6** and
  **`docs/implementation-0.2.0-worker-followups.md`, "Deferred work":** T6 has
  landed; only T7b remains open.
- **`docs/results.md`**, row "Monte Carlo manufacturing tolerances (T1–T5)": T6 is
  done. Suggested text: "T6 finds a budget from limits and a yield: a Cooke budget
  for 90 % has 0.9199 [0.9017, 0.9350], and 0.9102 to 0.9375 with 16 other seeds, in
  3.96 s. See [T6 report](t6-inverse-tolerancing-report.md)."

## 9. Questions for the owner

1. **Default cost weights.** All are 1, at reference values I chose. Do you have
   prices or a shop's price list to set them from?
2. **Default ranges.** Are ±0.3 arcmin, ±0.2 fringes of power and ±0.01 mm of
   thickness the tightest you want offered without asking? They decide when a target
   counts as unreachable.
3. **ISO 12123 and ISO 10110-11.** Can you check the three glass steps and the
   general tolerances against the texts?
