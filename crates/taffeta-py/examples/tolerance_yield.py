"""The yield of a toleranced Cooke triplet, from its Format 1 document.

`data/cooke_toleranced.assembly.json` states ISO 10110 tolerances next to the
prescription. The script lists the callouts that are not sampled as written,
ranks the others one at a time, compares their root sum of squares with a Monte
Carlo run, and prints the yield with its error. It then rebuilds the worst build
alone. With matplotlib installed a figure comes with the numbers.

The requirements are chosen so that the yield is neither 0 nor 1. They are not a
specification.

    python crates/taffeta-py/examples/tolerance_yield.py
"""

from pathlib import Path

import numpy as np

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


def main() -> None:
    """Print the analysis, then plot it if matplotlib is there."""
    model = taffeta.ToleranceModel.from_file(DOCUMENT)
    print(f"model: {len(model.tolerances())} tolerances, {model.dimensions} dimensions")
    for finding in [*model.findings(), *model.build_findings()]:
        print(f"  finding ({finding.kind}) {finding}")

    axis = taffeta.Metric.rms_wavefront(taffeta.Field.on_axis(), LAMBDA_NM)
    edge = taffeta.Metric.rms_wavefront(taffeta.Field.angle_y(FIELD_DEG), LAMBDA_NM)
    evaluation = taffeta.Evaluation([axis, edge], taffeta.BackFocus.best(axis))

    report = taffeta.SensitivityReport.run(model, evaluation)
    tolerances = model.tolerances()
    print(f"largest changes at {FIELD_DEG:g} deg, one error at a time:")
    for index, change in report.ranking(1)[:5]:
        print(f"  {change:.5f} waves  {tolerances[index].kind:<12} {tolerances[index].path}")

    requirements = [taffeta.Requirement.at_most(limit) for limit in LIMITS_WAVES]
    monte_carlo = taffeta.MonteCarlo(evaluation, requirements, trials=TRIALS, seed=1)
    result = monte_carlo.run(model)
    for metric, (name, summary) in enumerate(zip(("on axis", "off axis"), result.metrics)):
        rss = report.rss(metric)
        print(
            f"{name}: nominal {summary.nominal:.4f}, Monte Carlo {summary.mean:.4f} +- "
            f"{summary.std_dev:.4f}, RSS {rss.mean:.4f} +- {rss.std_dev:.4f} waves"
        )
        for share, interval in summary.percentiles:
            print(
                f"  {share:4.0%} of the builds are below {interval.value:.4f} "
                f"[{interval.low:.4f}, {interval.high:.4f}]"
            )

    passing = result.yielded.share
    print(
        f"yield: {passing.value:.3f} [{passing.low:.3f}, {passing.high:.3f}], standard error between "
        f"scrambles {result.yielded.standard_error:.4f}, {result.failed} builds failed"
    )

    # The worst build again, alone: the same errors and the same numbers.
    worst = int(np.nanargmax(result.values[:, 1]))
    trial = monte_carlo.trial(model, worst)
    assert trial.measured is not None
    assert np.array_equal(trial.measured.values, result.values[worst])
    system, moved_mm = evaluation.compensate(model.nominal, model.system(trial.errors))
    efl = system.resolve().paraxial(LAMBDA_NM).efl_mm
    print(
        f"worst build: trial {worst}, {trial.measured.values[1]:.4f} waves off axis, "
        f"refocused by {moved_mm:+.4f} mm, EFL {efl if efl is not None else float('nan'):.4f} mm"
    )

    plot(result)


def plot(result: taffeta.MonteCarloResult) -> None:
    """The distribution of both metrics, when matplotlib is installed."""
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("\nmatplotlib is not installed: skipping the plot (pip install matplotlib)")
        return

    figure, axes = plt.subplots(figsize=(7.0, 4.0))
    fractions = (np.arange(len(result)) + 1.0) / len(result)
    for column, (name, limit) in enumerate(zip(("on axis", f"{FIELD_DEG:g}°"), LIMITS_WAVES)):
        (line,) = axes.plot(np.sort(result.values[:, column]), fractions, label=name)
        axes.axvline(limit, color=line.get_color(), linestyle="--", linewidth=1.0)
    axes.set(
        title=f"Yield {result.yielded.share.value:.3f}",
        xlabel="RMS wavefront error (waves)",
        ylabel="share of builds below",
        ylim=(0.0, 1.0),
    )
    axes.legend(fontsize="small")
    axes.grid(alpha=0.3)
    figure.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
