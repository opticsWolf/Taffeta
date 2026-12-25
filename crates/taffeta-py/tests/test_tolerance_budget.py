"""Tolerance budgets: from a requirement and a yield to the callouts.

The search itself is tested in Rust. Here the binding is compared with the Rust
example `crates/taffeta/examples/inverse_tolerancing.rs`, which solves the same
problem and writes its document, and every option has to reach the engine.
"""

import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

import taffeta
from conftest import D_LINE, REPO

COOKE = REPO / "crates" / "taffeta-py" / "examples" / "data" / "cooke_toleranced.assembly.json"
DOUBLET = REPO / "crates" / "taffeta-io" / "tests" / "data" / "example-doublet.assembly.json"
SINGLET = {
    "format": "taffeta.component/1",
    "kind": "stack",
    "name": "singlet",
    "medium": {"ref": "N-BK7"},
    "surfaces": [
        {
            "geometry": {"type": "conic", "radius_mm": radius_mm, "conic": 0.0},
            "interaction": {"type": "refractive"},
            "aperture": {"outer": {"type": "circle", "radius_mm": 10.0}},
            "tolerances": {},
            **after,
        }
        for radius_mm, after in [
            (100.0, {"to_next_mm": 5.0, "medium_after": {"ref": "N-BK7"}}),
            (-80.0, {}),
        ]
    ],
}


def singlet() -> taffeta.ComponentDocument:
    """An N-BK7 singlet without tolerances."""
    return taffeta.ComponentDocument.from_dict(SINGLET)


def focal_length_run(half_band_mm: float, trials: int = 256) -> taffeta.MonteCarlo:
    """The focal length must stay within a band around its nominal value."""
    evaluation = taffeta.Evaluation([taffeta.Metric.focal_length(D_LINE)], taffeta.NoCompensation())
    nominal = taffeta.ToleranceModel.from_document(singlet()).nominal
    efl = float(evaluation.measure(nominal).values[0])
    band = taffeta.Requirement.between(efl - half_band_mm, efl + half_band_mm)
    return taffeta.MonteCarlo(evaluation, [band], trials=trials, seed=3)


def cooke_search() -> taffeta.InverseTolerancing:
    """The search of the Rust example."""
    axis = taffeta.Metric.rms_wavefront(taffeta.Field.on_axis(), D_LINE)
    edge = taffeta.Metric.rms_wavefront(taffeta.Field.angle_y(5.0), D_LINE)
    evaluation = taffeta.Evaluation([axis, edge], taffeta.BackFocus.best(axis))
    limits = [taffeta.Requirement.at_most(limit) for limit in (0.15, 0.26)]
    return taffeta.InverseTolerancing(taffeta.MonteCarlo(evaluation, limits, seed=1), 0.9)


def test_the_budget_equals_rust(tmp_path: Path) -> None:
    """The same document, float for float, and the same words."""
    cargo = shutil.which("cargo")
    if cargo is None:
        pytest.skip("cargo is not on PATH, so the Rust reference cannot be computed here")
    written = tmp_path / "budget.json"
    command = [cargo, "run", "--release", "--quiet", "-p", "taffeta", "--example", "inverse_tolerancing"]
    completed = subprocess.run(  # noqa: S603 - a fixed command in this repository
        [*command, "--", "--out", str(written)],
        cwd=REPO,
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=1800,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr

    search = cooke_search()
    budget = search.solve(taffeta.AssemblyDocument.from_file(COOKE))
    assert budget.outcome == "reached" and budget.is_reached
    assert budget.document.to_dict() == json.loads(written.read_text(encoding="utf-8"))
    assert completed.stdout.splitlines()[0] == f"reached: {budget.reason}"
    assert completed.stdout.count(" (as stated)") == sum(e.status == "stated" for e in budget.entries)
    for each in budget.rounds:
        assert f"  {each.position:>4}  {each.expected:.4f}  {each.yielded.share.value:.4f}" in completed.stdout

    # The document alone gives the confirming run again.
    assert budget.components == {}
    forward = search.run.run(taffeta.ToleranceModel.from_text(budget.document.to_text()))
    np.testing.assert_array_equal(forward.values, budget.confirmation.values)
    np.testing.assert_array_equal(forward.errors, budget.confirmation.errors)
    assert forward.finding_count == budget.confirmation.finding_count
    assert budget.yielded.share.low >= budget.required_yield == 0.9
    assert sum(entry.share for entry in budget.entries) == pytest.approx(1.0)


def test_rules_reach_the_engine() -> None:
    """Fixed, left out, limited and weighted tolerances."""
    run = focal_length_run(1.0)
    search = taffeta.InverseTolerancing(
        run,
        0.8,
        kinds={
            "tilt": taffeta.BudgetRule.leave_out(),
            "thickness": taffeta.BudgetRule.fixed(0.07),
            "power": taffeta.BudgetRule(3.0, 1.0, cost=2.5),
        },
        callouts={"surfaces[0].tolerances.form.power_fringes": taffeta.BudgetRule(cost=4.0)},
        max_rounds=20,
        max_trials=9999,
    )
    assert (search.required_yield, search.max_rounds, search.max_trials) == (0.8, 20, 9999)
    assert search.run.seed == 3
    budget = search.solve(singlet())
    assert budget.is_reached, budget.reason
    entries = {entry.path: entry for entry in budget.entries}
    assert not any(entry.kind == "tilt" for entry in budget.entries)
    assert any(finding.kind == "not_budgeted" for finding in budget.findings)
    thickness = next(entry for entry in budget.entries if entry.kind == "thickness")
    assert (thickness.status, thickness.value, thickness.cost) == ("fixed", 0.07, None)
    powers = [entry for entry in budget.entries if entry.kind == "power"]
    assert len(powers) == 2, list(entries)
    assert sorted(entry.cost or 0.0 for entry in powers) == [2.5, 4.0]
    limited = next(entry for entry in powers if entry.cost == 2.5)
    assert limited.allowed == (3.0, 1.0) and 1.0 <= limited.value <= 3.0
    assert budget.trials == 256 * len(budget.rounds)


def test_every_miss_has_its_own_outcome() -> None:
    """Out of reach, out of effort and too few trials are told apart."""
    document = singlet()
    focal = taffeta.Evaluation([taffeta.Metric.focal_length(D_LINE)], taffeta.NoCompensation())
    wrong = taffeta.MonteCarlo(focal, [taffeta.Requirement.at_most(10.0)])
    nominal = taffeta.InverseTolerancing(wrong, 0.9).solve(document)
    assert nominal.outcome == "nominal_misses" and nominal.is_unreachable
    tightest = taffeta.InverseTolerancing(focal_length_run(0.001), 0.9).solve(document)
    assert tightest.outcome == "tightest_misses" and tightest.is_unreachable
    few = taffeta.InverseTolerancing(focal_length_run(5.0, trials=64), 0.99).solve(document)
    assert few.outcome == "too_few_trials" and few.is_unfinished
    for budget in (nominal, tightest, few):
        assert not budget.is_reached and budget.reason
        assert budget.position[0] == budget.position[1]


def test_component_files_get_the_budget(presets: taffeta.MaterialLibrary) -> None:
    """An assembly that names its parts returns them, and forgets the folder."""
    source = taffeta.AssemblyDocument.from_file(DOUBLET)
    evaluation = taffeta.Evaluation([taffeta.Metric.focal_length(D_LINE)], taffeta.NoCompensation())
    run = taffeta.MonteCarlo(evaluation, [taffeta.Requirement.at_least(1.0)], trials=64)
    budget = taffeta.InverseTolerancing(run, 0.5).solve(source, presets)
    document = budget.document
    assert isinstance(document, taffeta.AssemblyDocument) and document.folder is None
    assert sorted(budget.components) == sorted(source.component_names)
    model = taffeta.ToleranceModel.from_document(document, presets, components=budget.components)
    np.testing.assert_array_equal(run.run(model).values, budget.confirmation.values)
    np.testing.assert_array_equal(run.run(budget.model).values, budget.confirmation.values)
    # Without them the old files are not read by mistake.
    with pytest.raises(taffeta.TaffetaError, match="did not supply"):
        taffeta.ToleranceModel.from_document(document, presets)


def test_settings_that_cannot_be_used_say_why() -> None:
    """A wrong kind, path, value or yield is an error."""
    run = focal_length_run(1.0)
    rule = taffeta.BudgetRule()
    with pytest.raises(ValueError, match="'?\"?radii"):
        taffeta.InverseTolerancing(run, 0.9, kinds={"radii": rule})
    for search in (
        taffeta.InverseTolerancing(run, 1.5),
        taffeta.InverseTolerancing(run, 0.9, max_rounds=1),
        taffeta.InverseTolerancing(run, 0.9, callouts={"surfaces[7].tolerances.form.power_fringes": rule}),
        taffeta.InverseTolerancing(run, 0.9, kinds={"power": taffeta.BudgetRule(cost=-1.0)}),
    ):
        with pytest.raises(taffeta.TaffetaError):
            search.solve(singlet())


def test_a_mounting_error_is_budgeted_only_with_a_rule() -> None:
    """Without one a stated callout stays as stated; with one it is chosen."""
    lens = {"id": "L", "component": {"inline": SINGLET}, "frame": {"decenter_mm": [0, 0, 0]}}
    lens["tolerances"] = {"centering": {"tilt_arcmin": 2.0, "datum_ref": "M"}}
    assembly = taffeta.AssemblyDocument.from_dict(
        {
            "format": "taffeta.assembly/1",
            "name": "mounted singlet",
            "datums": {"M": {"kind": "mechanical_axis"}},
            "instances": [lens],
        }
    )
    path = "instances[L].tolerances.centering.tilt_arcmin"
    run = focal_length_run(1.0)
    plain = taffeta.InverseTolerancing(run, 0.8).solve(assembly)
    assert {e.path: e.status for e in plain.entries if e.kind == "mount_tilt"} == {path: "stated"}
    ruled = taffeta.InverseTolerancing(run, 0.8, kinds={"mount_tilt": taffeta.BudgetRule(cost=2.0)})
    (entry,) = [e for e in ruled.solve(assembly).entries if e.kind == "mount_tilt"]
    assert (entry.path, entry.status, entry.cost) == (path, "budgeted", 2.0)


def test_the_standard_values_are_one_table() -> None:
    """Every kind has its ladder, its defaults and its source."""
    table = taffeta.standard_values()
    assert len(table) == 15
    # What a mount can hold has no source, and the table says so.
    mounting = {"mount_tilt", "mount_decenter", "axial_position", "roll", "cement_wedge", "bond_thickness"}
    assert {kind for kind, row in table.items() if row.source.startswith("provisional")} == mounting
    for kind, row in table.items():
        assert row.kind == kind and row.source
        assert row.values == sorted(row.values, reverse=True)
        assert {row.reference, row.loosest, row.tightest} <= set(row.values)
    assert table["index"].values[:3] == [0.002, 0.001, 0.0005]


def test_a_rule_keeps_what_it_is_given() -> None:
    """The getters, equality and the text of a rule."""
    rule = taffeta.BudgetRule(tightest=0.5, cost=3.0)
    assert (rule.action, rule.loosest, rule.tightest, rule.value, rule.cost) == ("vary", None, 0.5, None, 3.0)
    fixed = taffeta.BudgetRule.fixed(0.2)
    assert (fixed.action, fixed.value, fixed.loosest) == ("fixed", 0.2, None)
    assert taffeta.BudgetRule.leave_out().action == "leave_out"
    assert rule == taffeta.BudgetRule(None, 0.5, cost=3.0) != fixed
    assert "tightest 0.5" in repr(rule)
