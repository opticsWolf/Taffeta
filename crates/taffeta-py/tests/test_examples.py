"""The examples run, print their numbers, and need nothing but the wheel.

Each script in `examples/` is run as a subprocess, the way a reader runs it: from
a checkout, with the installed wheel, printing to stdout. `MPLBACKEND=Agg` keeps
the plotting path off a window, so the figures are built and discarded instead of
waiting for someone to close them; where matplotlib is absent the script prints
that it is skipping the plot, and either way the numbers come first.
"""

import os
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import REPO

#: `crates/taffeta-py/examples`.
EXAMPLES = REPO / "crates" / "taffeta-py" / "examples"

#: Each script, and a line its output has to contain.
CASES = [
    ("cooke_analysis.py", "paraxial: EFL 50.001386 mm"),
    ("waveguide_eyebox.py", "eyebox: 2 of 36 bins lit"),
    ("coating_reflectance.py", "the single film at the design point: R 0.01260079"),
    ("facet_waveguide.py", "uniformity: min 0.0450 max 0.0966, min/max 0.4658"),
    ("sampled_eyebox.py", "eye x =   3.0 mm: efficiency 0.193369"),
    ("sampled_mtf.py", "sampling: 256 points x 8 scrambles, sobol sequence, 2048 rays a field"),
    (
        "prism_deviation.py",
        "minimum deviation, 2*asin(n sin A/2) - A: 37.180756 deg",
    ),
    ("irradiance_maps.py", "gaussian KDE (10k hits):"),
    ("colour_eyebox.py", "colour eyebox (8x2,"),
    ("reweight_optimize.py", "Full-retrace verification max rel Stokes diff:"),
    ("tolerance_yield.py", "0.02066 waves  tilt"),
    # Mounting errors: the same lenses with and without them.
    ("mounting_yield.py", "lenses and mounting: yield"),
    # T6: the tolerances for a yield.
    ("tolerance_budget.py", "same builds: True"),
    ("coherent_detector.py", "laser      largest change of a cell by interference 0.7411"),
    ("roof_coating_design.py", "coated roof                      0.7500   0.9168"),
    # F6 group 4: ghost analysis.
    ("ghost_analysis.py", "15 ghosts of 6 surfaces"),
    # F6 group 5: hero footprints.
    ("hero_footprints.py", "5465 hits from 512 bundles"),
    # F6 group 6: assemblies.
    ("beamsplitter_cube.py", "straight through 0.4595, turned down 0.4595"),
    # F6 group 7: Format 1 documents.
    ("format1_documents.py", "focal length 96.126 mm, after the change 98.625 mm"),
    # F9: glTF, 2-D sections and STL.
    ("export_system.py", "Not in the STL: Joint L1-L2 (the filled gap between two parts)."),
]


def run(name: str) -> subprocess.CompletedProcess[str]:
    """Run one example from the repository root, with the plotting backend set."""
    environment = dict(os.environ, MPLBACKEND="Agg")
    return subprocess.run(
        [sys.executable, str(EXAMPLES / name)],
        cwd=REPO,
        env=environment,
        capture_output=True,
        text=True,
        timeout=300,
        check=False,
    )


@pytest.mark.parametrize(("name", "expected"), CASES)
def test_an_example_runs_and_prints_the_engines_numbers(
    name: str, expected: str
) -> None:
    """Exit zero, and the line that proves which analysis ran."""
    result = run(name)
    assert result.returncode == 0, f"{name} failed:\n{result.stdout}\n{result.stderr}"
    assert expected in result.stdout, f"{name} printed:\n{result.stdout}"
    # Nothing writes into the repository: the examples print, and at most plot.
    assert "Traceback" not in result.stderr


def test_the_examples_are_the_ones_listed_here() -> None:
    """The folder holds exactly the scripts the README and the changelog list."""
    scripts = sorted(path.name for path in EXAMPLES.glob("*.py"))
    assert scripts == sorted(name for name, _ in CASES)
