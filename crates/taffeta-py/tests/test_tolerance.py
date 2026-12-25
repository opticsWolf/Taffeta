"""Tolerancing: a Format 1 document's callouts, sensitivities and random builds.

The numbers are compared with Rust, not with themselves. The Rust side is
`crates/taffeta/examples/tolerancing_reference.rs`. It is run here, on the same
document with the same settings, and every float has to be equal. No expected
Monte Carlo value is written down: past 32 dimensions they follow the engine's
pseudo-random stream, which may change between versions.
"""

import json
import math
import shutil
import subprocess
import threading
import time
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np
import pytest

import taffeta
from conftest import D_LINE, REPO

#: The toleranced triplet, one assembly with its components inside.
COOKE = REPO / "crates" / "taffeta-py" / "examples" / "data" / "cooke_toleranced.assembly.json"
#: The shipped doublet, an assembly that names its components by path.
DOUBLET = REPO / "crates" / "taffeta-io" / "tests" / "data" / "example-doublet.assembly.json"

#: Two lenses in a cell, with tolerances for how each part and the cell sit.
MOUNTED = REPO / "crates" / "taffeta-io" / "tests" / "data" / "example-mounted-pair.assembly.json"

AXIS = taffeta.Field.on_axis()
EDGE = taffeta.Field.angle_y(5.0)
#: The F and C lines, nm.
F_LINE, C_LINE = 486.1327, 656.2725


def wavefront(field: taffeta.Field) -> taffeta.Metric:
    """The RMS wavefront at the d line."""
    return taffeta.Metric.rms_wavefront(field, D_LINE)


def paraxial_evaluation() -> taffeta.Evaluation:
    """Both wavefronts at the paraxial focus."""
    return taffeta.Evaluation([wavefront(AXIS), wavefront(EDGE)], taffeta.BackFocus.paraxial(D_LINE))


@pytest.fixture(scope="module")
def model() -> taffeta.ToleranceModel:
    """The triplet with every default."""
    return taffeta.ToleranceModel.from_file(COOKE)


# ------------------------------------------------------------- against Rust


@pytest.fixture(scope="module")
def reference() -> dict[str, Any]:
    """What the Rust program prints for the same document."""
    cargo = shutil.which("cargo")
    if cargo is None:
        pytest.skip("cargo is not on PATH, so the Rust reference cannot be computed here")
    completed = subprocess.run(  # noqa: S603 - a fixed command in this repository
        [
            cargo,
            "run",
            "--release",
            "--quiet",
            "-p",
            "taffeta",
            "--example",
            "tolerancing_reference",
            "--",
            str(COOKE),
        ],
        cwd=REPO,
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=1800,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    loaded: dict[str, Any] = json.loads(completed.stdout)
    return loaded


def same(python: Any, rust: Any, where: str = "") -> int:
    """Asserts bit equality of nested values and returns how many floats agreed."""
    if isinstance(python, float):
        # Rust prints floats as text, because JSON has no infinity.
        expected = float(rust)
        both_nan = math.isnan(python) and math.isnan(expected)
        assert both_nan or python == expected, f"{where}: {python!r} against {rust}"
        return 1
    if isinstance(python, dict):
        assert python.keys() == rust.keys(), where
        return sum(same(value, rust[key], f"{where}.{key}") for key, value in python.items())
    if isinstance(python, (list, tuple)):
        assert len(python) == len(rust), where
        return sum(same(a, b, f"{where}[{i}]") for i, (a, b) in enumerate(zip(python, rust)))
    assert python == rust, f"{where}: {python!r} against {rust!r}"
    return 0


def measured(value: taffeta.Measured | None) -> dict[str, Any] | None:
    """One measurement as the Rust program prints it."""
    if value is None:
        return None
    return {
        "values": value.values.tolist(),
        "adjustment_mm": value.adjustment_mm,
        "transmitted": value.transmitted,
    }


def yielded(value: taffeta.Yield | None) -> list[float] | None:
    """One yield as the Rust program prints it."""
    if value is None:
        return None
    return [value.share.value, value.share.low, value.share.high, value.standard_error]


def case(
    model: taffeta.ToleranceModel, evaluation: taffeta.Evaluation, result: taffeta.MonteCarloResult
) -> dict[str, Any]:
    """Everything one model and one run report, as the Rust program prints it."""
    report = taffeta.SensitivityReport.run(model, evaluation)
    metrics = range(len(evaluation.metrics()))
    rss = [report.rss(metric) for metric in metrics]
    trials = [result.trial(index) for index in range(len(result))]
    return {
        "tolerances": [
            {
                "path": each.path,
                "surfaces": each.surfaces,
                "unit": each.unit,
                "components": each.components,
                "dimensions": each.dimensions,
                "numbers": [each.minus, each.plus, each.centre, each.half_width],
                "std_devs": each.std_devs.tolist(),
            }
            for each in model.tolerances()
        ],
        "findings": [[each.path, each.detail] for each in model.findings()],
        "build_findings": [[each.path, each.detail] for each in model.build_findings()],
        "sensitivity": {
            "nominal": measured(report.nominal),
            "entries": [
                {
                    "tolerance": entry.tolerance,
                    "component": entry.component,
                    "at_minus": measured(entry.at_minus),
                    "at_plus": measured(entry.at_plus),
                }
                for entry in report.entries()
            ],
            "ranking": [report.ranking(metric) for metric in metrics],
            "order": report.order(),
            "rss": [[each.mean, each.std_dev, each.change_at_limits] for each in rss],
        },
        "monte_carlo": {
            "nominal": measured(result.nominal),
            "yielded": yielded(result.yielded),
            "failed": result.failed,
            "sobol_dimensions": result.sobol_dimensions,
            "pseudo_dimensions": result.pseudo_dimensions,
            "metrics": [
                {
                    "moments": [each.nominal, each.mean, each.std_dev],
                    "percentiles": [
                        [share, interval.value, interval.low, interval.high]
                        for share, interval in each.percentiles
                    ],
                    "yielded": yielded(each.yielded),
                }
                for each in result.metrics
            ],
            "trials": [
                {
                    "errors": trial.errors.tolist(),
                    "measured": measured(trial.measured),
                    "failure": trial.failure,
                }
                for trial in trials
            ],
        },
    }


def test_the_defaults_equal_rust(model: taffeta.ToleranceModel, reference: dict[str, Any]) -> None:
    """39 dimensions, so the last tolerances are pseudo-random."""
    evaluation = paraxial_evaluation()
    run = taffeta.MonteCarlo(evaluation, [None, taffeta.Requirement.at_most(0.66)], trials=128, seed=1)
    mine = case(model, evaluation, run.run(model))
    assert mine["monte_carlo"]["pseudo_dimensions"] == 7
    assert same(mine, reference["default"]) > 5000


def test_every_changed_option_equals_rust(reference: dict[str, Any]) -> None:
    """Every option away from its default, best focus and pseudo-random points."""
    uniform = taffeta.Distribution.uniform()
    options = taffeta.ToleranceOptions(
        radius=uniform,
        thickness=uniform,
        form=taffeta.Distribution.parabolic(),
        material=taffeta.Distribution.truncated_normal(3.0),
        centering=taffeta.CenteringSampling.per_axis(uniform),
        irregularity=taffeta.IrregularityModel.low_order_zernike(),
        power=taffeta.PowerRule.surface_normal(),
        melt=taffeta.MeltCorrelation.per_glass(),
    )
    evaluation = taffeta.Evaluation(
        [wavefront(AXIS), wavefront(EDGE)], taffeta.BackFocus.best(wavefront(AXIS), 0.2)
    )
    run = taffeta.MonteCarlo(
        evaluation,
        [taffeta.Requirement.at_most(0.15), taffeta.Requirement.between(0.2, 0.26)],
        trials=32,
        batches=4,
        sequence=taffeta.Sequence.pseudo(),
        seed=7,
        percentiles=[0.25, 0.75],
        confidence=0.8,
    )
    changed = taffeta.ToleranceModel.from_file(COOKE, options=options)
    mine = case(changed, evaluation, run.run(changed))
    assert mine["monte_carlo"]["sobol_dimensions"] == 0
    assert same(mine, reference["changed"]) > 3000


def test_every_metric_and_the_failed_builds_equal_rust(reference: dict[str, Any]) -> None:
    """Every metric without compensation, at errors that some builds do not survive."""
    options = taffeta.ToleranceOptions(
        irregularity=taffeta.IrregularityModel.half_astigmatism_half_spherical()
    )
    huge = taffeta.ToleranceModel.from_file(COOKE, options=options).scaled(1000.0)
    evaluation = taffeta.Evaluation(
        [
            taffeta.Metric.rms_spot(EDGE, [F_LINE, D_LINE, C_LINE]),
            taffeta.Metric.mtf(EDGE, D_LINE, 20.0, "tangential"),
            taffeta.Metric.mtf(EDGE, D_LINE, 20.0, "sagittal"),
            taffeta.Metric.mtf(EDGE, D_LINE, 20.0),
            taffeta.Metric.focal_length(D_LINE),
            taffeta.Metric.back_focus(D_LINE),
            taffeta.Metric.boresight(AXIS, D_LINE),
        ],
        taffeta.NoCompensation(),
        taffeta.MetricRays(
            taffeta.PupilPattern.sobol(64, 3), aiming="real", mtf=taffeta.SampledMtf(64, 2)
        ),
    )
    requirements = [
        None,
        taffeta.Requirement.at_least(0.3),
        None,
        None,
        taffeta.Requirement.between(49.9, 50.1),
        None,
        None,
    ]
    run = taffeta.MonteCarlo(evaluation, requirements, trials=16, batches=2, seed=3)
    result = run.run(huge)
    assert same(case(huge, evaluation, result), reference["plain"]) > 1000

    # The arrays say the same as the trials: a failed build is NaN, not a gap.
    assert 0 < result.failed < len(result) == 16
    failures = dict(result.failures())
    assert len(failures) == result.failed == int(np.sum(~result.measurable))
    assert result.values.shape == (16, 7) and result.errors.shape == (16, huge.components)
    for index in range(16):
        trial = result.trial(index)
        assert np.array_equal(result.errors[index], trial.errors)
        assert result.measurable[index] == (index not in failures)
        assert trial.failure == failures.get(index)
        if trial.measured is None:
            assert np.isnan(result.values[index]).all()
            assert np.isnan(result.adjustments_mm[index]) and np.isnan(result.transmitted[index])
        else:
            assert np.array_equal(result.values[index], trial.measured.values)
            assert result.adjustments_mm[index] == trial.measured.adjustment_mm
            assert result.transmitted[index] == trial.measured.transmitted


def test_a_rebuilt_trial_equals_rust(model: taffeta.ToleranceModel, reference: dict[str, Any]) -> None:
    """Trial 5 alone: its system, its measurement and its refocus."""
    evaluation = paraxial_evaluation()
    run = taffeta.MonteCarlo(evaluation, trials=128, seed=1)
    trial = run.trial(model, 5)
    build = model.system(trial.errors)
    refocused, adjustment_mm = evaluation.compensate(model.nominal, build)
    expected = reference["rebuilt"]
    same(measured(evaluation.measure(build)), expected["measured"])
    same(adjustment_mm, expected["adjustment_mm"])
    # Measured as it stands, the refocused system has the values of the run.
    assert trial.measured is not None
    assert trial.measured.adjustment_mm == adjustment_mm
    again = taffeta.Evaluation([wavefront(AXIS), wavefront(EDGE)], taffeta.NoCompensation())
    assert np.array_equal(again.measure(refocused).values, trial.measured.values)


# ------------------------------------------------------------ the documents


def test_findings_cannot_be_missed(model: taffeta.ToleranceModel) -> None:
    """Their number is in the repr of the model and of a result, and `str` lists them."""
    (finding,) = model.findings()
    assert finding.kind == "report_only"
    assert finding.path == "instances[C1].surfaces[0].tolerances.imperfections"
    assert finding.detail == "surface imperfections do not move rays"
    (built,) = model.build_findings()
    assert built.kind == "no_image_plane"
    assert repr(model) == "<ToleranceModel 27 tolerances, 39 dimensions, 1 finding, 1 build finding>"
    assert str(model).splitlines()[1:] == [f"  report_only: {finding}", f"  no_image_plane: {built}"]

    result = taffeta.MonteCarlo(paraxial_evaluation(), trials=16, batches=2).run(model)
    assert result.finding_count == 2
    assert "2 model findings" in repr(result)


def test_an_assembly_finds_its_components(presets: taffeta.MaterialLibrary) -> None:
    """By path next to the file, or by name from text the caller supplies."""
    from_file = taffeta.ToleranceModel.from_file(str(DOUBLET), presets)
    assert [each.kind for each in from_file.tolerances()] == [
        "radius",
        "tilt",
        "power",
        "irregularity",
        "tilt",
        "mount_tilt",
        "cement_wedge",
        "bond_thickness",
    ]
    assert "not_mapped" in {each.kind for each in from_file.findings()}

    text = DOUBLET.read_text(encoding="utf-8")
    names = [instance["component"]["path"] for instance in json.loads(text)["instances"]]
    parts = {name: (DOUBLET.parent / name).read_text(encoding="utf-8") for name in names}
    from_text = taffeta.ToleranceModel.from_text(text, presets, components=parts)
    assert str(from_text) == str(from_file)
    with pytest.raises(taffeta.TaffetaError, match="the loader did not supply"):
        taffeta.ToleranceModel.from_text(text, presets)

    component = taffeta.ToleranceModel.from_text(parts[names[0]], presets)
    assert component.nominal.image_index is not None


def test_a_document_that_cannot_be_read_says_why(tmp_path: Path) -> None:
    """The message names the file, and the line where there is one."""
    missing = tmp_path / "missing.json"
    with pytest.raises(taffeta.FormatError, match="missing.json"):
        taffeta.ToleranceModel.from_file(missing)
    with pytest.raises(taffeta.FormatError, match="line 1"):
        taffeta.ToleranceModel.from_text("{ not json")
    with pytest.raises(taffeta.FormatError, match="taffeta.component/1"):
        taffeta.ToleranceModel.from_text('{"format": "something/1"}')

    text = COOKE.read_text(encoding="utf-8")
    with pytest.raises(taffeta.FormatError, match=r"instances\[0\].component.inline: .*tilt_arcmon"):
        taffeta.ToleranceModel.from_text(text.replace("tilt_arcmin", "tilt_arcmon"))

    # An assembly with a broken part names the part's own file.
    broken = tmp_path / "pair.assembly.json"
    broken.write_text(DOUBLET.read_text(encoding="utf-8"), encoding="utf-8")
    with pytest.raises(taffeta.FormatError, match="example-l1.component.json"):
        taffeta.ToleranceModel.from_file(broken)


def test_the_coating_names_of_a_document_can_be_supplied(presets: taffeta.MaterialLibrary) -> None:
    """An unknown name is an error, or a finding where the document allows it."""
    document = json.loads(COOKE.read_text(encoding="utf-8"))
    part = document["instances"][0]["component"]["inline"]
    part["surfaces"][0]["coating"] = {"ref": "my-ar"}
    with pytest.raises(taffeta.TaffetaError, match="unknown coating `my-ar`"):
        taffeta.ToleranceModel.from_text(json.dumps(document), presets)
    part["surfaces"][0]["coating"]["optional"] = True
    text = json.dumps(document)

    def dropped(options: taffeta.ToleranceOptions) -> int:
        model = taffeta.ToleranceModel.from_text(text, presets, options)
        return sum(each.kind == "coating_dropped" for each in model.build_findings())

    stack = taffeta.LayerStack([taffeta.Layer("N-SK16", 100.0)])
    assert dropped(taffeta.ToleranceOptions()) == 1
    assert dropped(taffeta.ToleranceOptions(coatings={"my-ar": stack})) == 0


# ------------------------------------------------------- settings and errors


def test_the_options_keep_what_they_are_given() -> None:
    """The defaults are the engine's: 2 sigma, a disc, astigmatism, parabolic power."""
    default = taffeta.ToleranceOptions()
    for distribution in (default.radius, default.thickness, default.form, default.material):
        assert distribution == taffeta.Distribution.truncated_normal()
        assert distribution.sigmas == 2.0
    assert default.centering == taffeta.CenteringSampling.uniform_disc()
    assert default.irregularity == taffeta.IrregularityModel.astigmatism()
    assert default.power == taffeta.PowerRule.parabolic()
    assert default.melt == taffeta.MeltCorrelation.per_element()

    changed = taffeta.ToleranceOptions(
        form=taffeta.Distribution.uniform(), power=taffeta.PowerRule.surface_normal()
    )
    assert changed.form.kind() == "uniform" and changed.form.sigmas is None
    assert changed.form.std_dev == pytest.approx(1.0 / math.sqrt(3.0), rel=1e-15)
    assert changed.form.quantile(0.75) == 0.5
    assert changed.power.kind() == "surface_normal"
    assert changed.power != default.power
    assert "surface_normal" in repr(changed)

    assert (default.roll, default.mounting) == (taffeta.Distribution.truncated_normal(), "sampled")
    turned = taffeta.ToleranceOptions(roll=taffeta.Distribution.uniform(), mounting="reported")
    assert (turned.roll.kind(), turned.mounting) == ("uniform", "reported")
    assert repr(turned).endswith("roll uniform, mounting reported>")
    with pytest.raises(taffeta.TaffetaError, match='mounting must be "sampled" or "reported"'):
        taffeta.ToleranceOptions(mounting="ignored")


def test_mounting_errors_come_on_top_of_the_parts(presets: taffeta.MaterialLibrary) -> None:
    """A cell and its lenses move as bodies, and the lenses' own draws stay."""
    sampled = taffeta.ToleranceModel.from_file(MOUNTED, presets)
    reported = taffeta.ToleranceModel.from_file(
        MOUNTED, presets, options=taffeta.ToleranceOptions(mounting="reported")
    )
    own = len(reported.tolerances())
    parts, mounts = sampled.tolerances()[:own], sampled.tolerances()[own:]
    assert [str(each) for each in parts] == [str(each) for each in reported.tolerances()]
    assert [(each.kind, each.path, each.surfaces) for each in mounts] == [
        ("mount_tilt", "instances[L1].tolerances.centering.tilt_arcmin", [0, 1]),
        ("mount_decenter", "instances[L1].tolerances.centering.decenter_mm", [0, 1]),
        ("mount_tilt", "instances[L2].tolerances.centering.tilt_arcmin", [2, 3]),
        ("mount_decenter", "instances[L2].tolerances.centering.decenter_mm", [2, 3]),
        ("axial_position", "instances[L2].tolerances.axial_mm", [2, 3]),
        ("mount_tilt", "groups[cell].tolerances.centering.tilt_arcmin", [0, 1, 2, 3]),
        ("mount_decenter", "groups[cell].tolerances.centering.decenter_mm", [0, 1, 2, 3]),
        ("axial_position", "groups[cell].tolerances.axial_mm", [0, 1, 2, 3]),
    ]
    found = {each.path: each.kind for each in sampled.findings()}
    assert found["instances[L2].tolerances.roll_arcmin"] == "no_effect"
    assert "groups[cell].tolerances.centering" in {each.path for each in reported.findings()}

    run = taffeta.MonteCarlo(paraxial_evaluation(), trials=64, seed=5)
    with_mounts, without = run.run(sampled), run.run(reported)
    np.testing.assert_array_equal(
        with_mounts.errors[:, : without.errors.shape[1]], without.errors
    )
    assert not np.array_equal(with_mounts.values, without.values)


def test_a_mounting_error_is_the_document_with_the_part_moved(
    presets: taffeta.MaterialLibrary,
) -> None:
    """The gap in front of a lens that stands on another is its axial error."""
    document = taffeta.AssemblyDocument.from_file(MOUNTED).to_dict()
    folder = MOUNTED.parent
    longer = json.loads(json.dumps(document))
    longer["instances"][1]["relations"][0]["gap_mm"] = 7.53

    def read(value: dict[str, Any]) -> taffeta.ToleranceModel:
        assembly = taffeta.AssemblyDocument.from_dict(value, folder)
        return taffeta.ToleranceModel.from_document(assembly, presets)

    model = read(document)
    errors = np.zeros(sum(each.components for each in model.tolerances()))
    first = 0
    for each in model.tolerances():
        if each.path == "instances[L2].tolerances.axial_mm":
            errors[first] = 0.03
        first += each.components
    evaluation = taffeta.Evaluation([taffeta.Metric.focal_length(D_LINE)], taffeta.NoCompensation())
    moved = evaluation.measure(model.system(errors)).values[0]
    assert moved == pytest.approx(evaluation.measure(read(longer).nominal).values[0], rel=1e-13)
    assert moved != evaluation.measure(model.nominal).values[0]


def test_the_power_rule_changes_only_the_power(model: taffeta.ToleranceModel) -> None:
    """The surface-normal rule bends a steep surface less, and is opt-in."""
    normal = taffeta.ToleranceModel.from_file(
        COOKE, options=taffeta.ToleranceOptions(power=taffeta.PowerRule.surface_normal())
    )
    evaluation = taffeta.Evaluation([taffeta.Metric.focal_length(D_LINE)], taffeta.NoCompensation())
    old = dict(taffeta.SensitivityReport.run(model, evaluation).ranking(0))
    new = dict(taffeta.SensitivityReport.run(normal, evaluation).ranking(0))
    for index, tolerance in enumerate(model.tolerances()):
        if tolerance.kind == "power":
            assert new[index] < old[index], tolerance
        else:
            assert new[index] == old[index], tolerance


def test_errors_keep_the_rust_message(model: taffeta.ToleranceModel) -> None:
    """What the engine refuses is a `TaffetaError`; a bad Python argument is not."""
    evaluation = paraxial_evaluation()
    with pytest.raises(taffeta.TaffetaError, match="100 trials cannot be split evenly into 8 batches"):
        taffeta.MonteCarlo(evaluation, trials=100).run(model)
    with pytest.raises(taffeta.TaffetaError, match="2 metrics need as many requirements, got 1"):
        taffeta.MonteCarlo(evaluation, [None]).run(model)
    with pytest.raises(taffeta.TaffetaError, match="a confidence lies between 0 and 1"):
        taffeta.MonteCarlo(evaluation, confidence=1.0).run(model)
    with pytest.raises(taffeta.TaffetaError, match="at least one metric"):
        taffeta.SensitivityReport.run(model, taffeta.Evaluation([], taffeta.NoCompensation()))
    with pytest.raises(taffeta.TaffetaError, match="39 error components, got 1"):
        model.system([0.0])
    with pytest.raises(taffeta.TaffetaError, match="a focus search needs a spot"):
        search = taffeta.BackFocus.best(taffeta.Metric.focal_length(D_LINE))
        taffeta.Evaluation([wavefront(AXIS)], search).measure(model.nominal)
    with pytest.raises(taffeta.TaffetaError, match="standard deviations, got 9"):
        nine = taffeta.ToleranceOptions(form=taffeta.Distribution.truncated_normal(9.0))
        taffeta.ToleranceModel.from_file(COOKE, options=nine)

    with pytest.raises(ValueError, match="unknown direction"):
        taffeta.Metric.mtf(AXIS, D_LINE, 20.0, "diagonal")
    with pytest.raises(taffeta.CoreError, match="aiming mode"):
        taffeta.MetricRays(aiming="guess")
    run = taffeta.MonteCarlo(evaluation, trials=16, batches=2)
    with pytest.raises(IndexError, match="trial 16 does not exist: the run has 16 trials"):
        run.trial(model, 16)
    with pytest.raises(IndexError):
        run.run(model).trial(16)
    report = taffeta.SensitivityReport.run(model, evaluation)
    for read in (report.ranking, report.rss):
        with pytest.raises(IndexError, match="metric 2 does not exist: the evaluation has 2 metrics"):
            read(2)


# ------------------------------------------------------------------ the runs


def test_a_trial_depends_only_on_its_seed_and_index(model: taffeta.ToleranceModel) -> None:
    """Rebuilt alone, or in another run of the same seed, it is the same build."""
    evaluation = paraxial_evaluation()
    run = taffeta.MonteCarlo(evaluation, trials=32, batches=4, seed=11)
    result = run.run(model)
    for index in (0, 13, 31):
        alone = run.trial(model, index)
        assert alone.index == index and alone.measured is not None
        assert np.array_equal(alone.errors, result.errors[index])
        assert np.array_equal(alone.measured.values, result.values[index])
    assert np.array_equal(run.run(model).values, result.values)
    other = taffeta.MonteCarlo(evaluation, trials=32, batches=4, seed=12)
    assert not np.array_equal(other.run(model).values, result.values)


def test_no_error_is_the_nominal_system(model: taffeta.ToleranceModel) -> None:
    """Zero errors, and a model scaled to zero, give the nominal values bit for bit."""
    evaluation = paraxial_evaluation()
    nominal = evaluation.measure(model.nominal).values
    assert np.array_equal(evaluation.measure(model.system(np.zeros(model.components))).values, nominal)
    result = taffeta.MonteCarlo(evaluation, trials=16, batches=2).run(model.scaled(0.0))
    assert np.array_equal(result.values, np.tile(nominal, (16, 1)))


def test_the_yield_is_the_share_of_the_values(model: taffeta.ToleranceModel) -> None:
    """The arrays reproduce the yield, the spread between scrambles and the percentiles."""
    limit = 0.66
    run = taffeta.MonteCarlo(
        paraxial_evaluation(),
        [None, taffeta.Requirement.at_most(limit)],
        trials=256,
        batches=8,
        percentiles=[0.5],
    )
    result = run.run(model)
    passed = result.values[:, 1] <= limit
    assert result.yielded.share.value == np.mean(passed)
    assert result.yielded.share.low < result.yielded.share.value < result.yielded.share.high
    batches = np.array([np.mean(passed[batch::8]) for batch in range(8)])
    standard_error = float(np.std(batches, ddof=1) / math.sqrt(8))
    assert result.yielded.standard_error == pytest.approx(standard_error, rel=1e-12)
    assert result.metrics[0].yielded is None
    ((share, median),) = result.metrics[1].percentiles
    assert share == 0.5 and median.value == np.sort(result.values[:, 1])[127]
    assert median.low < median.value < median.high


def ticks_inside(call: Callable[[], object]) -> tuple[int, float]:
    """How often another thread ran in the middle half of a call, and its length in s."""
    ticks: list[float] = []
    stop = threading.Event()

    def count() -> None:
        while not stop.is_set():
            ticks.append(time.perf_counter())
            time.sleep(0.001)

    thread = threading.Thread(target=count)
    thread.start()
    try:
        started = time.perf_counter()
        call()
        ended = time.perf_counter()
    finally:
        stop.set()
        thread.join()
    # The ends are left out: a switch there does not need the lock released.
    quarter = 0.25 * (ended - started)
    return sum(started + quarter < tick < ended - quarter for tick in ticks), ended - started


def test_a_long_run_lets_other_threads_work(model: taffeta.ToleranceModel) -> None:
    """Another Python thread makes progress in the middle of a run."""
    evaluation = paraxial_evaluation()
    trials = 2048
    while True:
        run = taffeta.MonteCarlo(evaluation, trials=trials)
        ticks, seconds = ticks_inside(lambda: run.run(model))
        if seconds > 0.2:
            break
        trials *= 2
    # The thread ticks every few milliseconds even on a loaded machine. With the
    # lock held for the whole run there is not one tick.
    assert ticks >= 5, f"{ticks} ticks in the middle of a {seconds:.2f} s run"
