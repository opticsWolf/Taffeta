"""The tolerances a Cooke triplet needs for a 90 % yield.

`tolerance_yield.py` asks what the tolerances of a document do to the image. This
script asks the reverse: which tolerances keep the RMS wavefront below a limit in
nine builds of ten. It replaces the tolerances that
`data/cooke_toleranced.assembly.json` states, prints the budget, and runs the
new document forward to show that it gives the confirmed yield.

The limits are chosen for the example. They are not a specification.

    python crates/taffeta-py/examples/tolerance_budget.py [budget.assembly.json]

With a file name the budget is written there.
"""

import sys
from pathlib import Path

import numpy as np

import taffeta

#: The triplet.
DOCUMENT = Path(__file__).resolve().parent / "data" / "cooke_toleranced.assembly.json"
#: The helium d line, nm.
LAMBDA_NM = 587.5618
#: The off-axis field, degrees.
FIELD_DEG = 5.0
#: The largest RMS wavefront error that passes, in waves, on axis and off axis.
LIMITS_WAVES = (0.15, 0.26)
#: The share of builds that must pass.
REQUIRED_YIELD = 0.9


def main() -> None:
    """Find the budget, print it, and check the document it wrote."""
    axis = taffeta.Metric.rms_wavefront(taffeta.Field.on_axis(), LAMBDA_NM)
    edge = taffeta.Metric.rms_wavefront(taffeta.Field.angle_y(FIELD_DEG), LAMBDA_NM)
    evaluation = taffeta.Evaluation([axis, edge], taffeta.BackFocus.best(axis))
    requirements = [taffeta.Requirement.at_most(limit) for limit in LIMITS_WAVES]
    run = taffeta.MonteCarlo(evaluation, requirements, trials=1024, seed=1)

    # `kinds` and `callouts` take a BudgetRule each: limits, a fixed value, a
    # cost weight, or "leave it out". Here every tolerance has the defaults.
    search = taffeta.InverseTolerancing(run, REQUIRED_YIELD)
    budget = search.solve(taffeta.AssemblyDocument.from_file(DOCUMENT))

    print(f"{budget.outcome}: {budget.reason}")
    print(f"{len(budget.rounds)} runs, {budget.trials} trials in all, seed {budget.seed}")
    print("largest shares:")
    for entry in sorted(budget.entries, key=lambda entry: -entry.share)[:8]:
        print(f"  {entry.share:6.1%}  ± {entry.value:<6g} {entry.unit:<7} {entry.path}")
    for finding in budget.findings:
        print(f"  finding ({finding.kind}) {finding}")

    # The document alone gives the confirming run again, bit for bit.
    assert isinstance(budget.document, taffeta.AssemblyDocument)
    text = budget.document.to_text()
    forward = run.run(taffeta.ToleranceModel.from_text(text))
    same = np.array_equal(forward.values, budget.confirmation.values, equal_nan=True)
    print(f"forward run of the written document: yield {forward.yielded.share.value:.4f}, same builds: {same}")

    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(text, encoding="utf-8")
        print(f"wrote {sys.argv[1]}")


if __name__ == "__main__":
    main()
