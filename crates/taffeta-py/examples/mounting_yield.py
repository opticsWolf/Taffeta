"""What mounting errors do to the yield of a toleranced Cooke triplet.

`data/cooke_toleranced.assembly.json` states the tolerances of the three lenses.
The script adds those of their assembly: each lens can lean, shift and stand too
near or too far in its cell, and the cell can sit wrongly in its barrel. It
prints the yield and the largest contributors without and with these errors. Both
runs draw the same errors for the lenses themselves, so the difference comes from
the mounting alone.

Every mounting value here is an example, not a recommendation. The requirements
are those of `tolerance_yield.py`, which are not a specification either.

    python crates/taffeta-py/examples/mounting_yield.py
"""

import json
from pathlib import Path
from typing import Any

import taffeta

#: The toleranced triplet.
DOCUMENT = Path(__file__).resolve().parent / "data" / "cooke_toleranced.assembly.json"
#: The helium d line, nm.
LAMBDA_NM = 587.5618
#: The off-axis field, degrees.
FIELD_DEG = 5.0
#: The largest RMS wavefront error that passes, in waves, on axis and off axis.
LIMITS_WAVES = (0.15, 0.26)
#: How many builds, in 8 independent scrambles.
TRIALS = 1024
#: One lens in the cell: lean in arcmin, shift and air gap in mm. Example values.
LENS = {
    "centering": {"tilt_arcmin": 1.5, "decenter_mm": 0.01, "datum_ref": "M"},
    "axial_mm": {"plus": 0.02},
}
#: The cell in the barrel. Example values.
CELL = {
    "centering": {"tilt_arcmin": 3.0, "decenter_mm": 0.05, "datum_ref": "M"},
    "axial_mm": {"plus": 0.1},
}


def mounted(document: dict[str, Any]) -> dict[str, Any]:
    """The triplet with an example of assembly tolerances."""
    document["datums"] = {"M": {"kind": "mechanical_axis"}}
    # Each lens stands on the one before. A spacer that is too long then moves
    # every lens behind it, as it does in a barrel.
    frames = [instance["frame"]["decenter_mm"][2] for instance in document["instances"]]
    for before, after in zip(document["instances"], document["instances"][1:]):
        length = before["component"]["inline"]["surfaces"][0]["to_next_mm"]
        gap = frames[document["instances"].index(after)] - frames[document["instances"].index(before)]
        del after["frame"]
        after["relations"] = [
            {
                "kind": "face_contact",
                "to": f"{before['id']}/1",
                "self_face": 0,
                "gap_mm": gap - length,
            }
        ]
    for instance in document["instances"]:
        instance["tolerances"] = LENS
    members = [instance["id"] for instance in document["instances"]]
    document["groups"] = [{"id": "cell", "members": members, "tolerances": CELL}]
    return document


def main() -> None:
    """Print the yield and the ranking without and with mounting errors."""
    document = mounted(json.loads(DOCUMENT.read_text(encoding="utf-8")))
    assembly = taffeta.AssemblyDocument.from_dict(document)

    axis = taffeta.Metric.rms_wavefront(taffeta.Field.on_axis(), LAMBDA_NM)
    edge = taffeta.Metric.rms_wavefront(taffeta.Field.angle_y(FIELD_DEG), LAMBDA_NM)
    evaluation = taffeta.Evaluation([axis, edge], taffeta.BackFocus.best(axis))
    requirements = [taffeta.Requirement.at_most(limit) for limit in LIMITS_WAVES]
    monte_carlo = taffeta.MonteCarlo(evaluation, requirements, trials=TRIALS, seed=1)

    for name, mounting in [("lenses alone", "reported"), ("lenses and mounting", "sampled")]:
        options = taffeta.ToleranceOptions(mounting=mounting)
        model = taffeta.ToleranceModel.from_document(assembly, options=options)
        report = taffeta.SensitivityReport.run(model, evaluation)
        result = monte_carlo.run(model)
        passing = result.yielded.share
        print(
            f"{name}: yield {passing.value:.3f} [{passing.low:.3f}, {passing.high:.3f}], "
            f"{len(model.tolerances())} tolerances, {model.dimensions} dimensions, "
            f"findings: {len(model.findings())}"
        )
        for metric, where in enumerate(("on axis", f"at {FIELD_DEG:g} deg")):
            summary, rss = result.metrics[metric], report.rss(metric)
            print(
                f"  {where}: Monte Carlo {summary.mean:.4f} +- {summary.std_dev:.4f}, "
                f"RSS {rss.mean:.4f} +- {rss.std_dev:.4f} waves"
            )
        print(f"  largest changes at {FIELD_DEG:g} deg, one error at a time:")
        tolerances = model.tolerances()
        for index, change in report.ranking(1)[:6]:
            print(f"    {change:.5f} waves  {tolerances[index].kind:<15} {tolerances[index].path}")


if __name__ == "__main__":
    main()
