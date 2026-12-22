"""Shared fixtures: where the repository is, and the catalogues the tests use.

The tests run from a wheel but they read the repository's fixtures, so they are
repository tests: `pytest crates/taffeta-py/tests` from the workspace root, or a
checkout on `sys.path`. A checkout that has no fixtures fails loudly rather than
quietly skipping the eighteen-file import test.
"""

from collections.abc import Iterator
from pathlib import Path

import pytest

import taffeta

#: `crates/taffeta-py/tests` → `crates/taffeta-py` → `crates` → the repository.
REPO = Path(__file__).resolve().parents[3]

#: The `.zmx` fixtures, the same directory the Rust import tests read.
FIXTURES = REPO / "crates" / "taffeta-io" / "tests" / "fixtures"

#: The helium d line, 587.5618 nm: the reference wavelength of both published
#: Cooke triplet prescriptions.
D_LINE = 587.5618


def fixture(name: str) -> Path:
    """One fixture's path."""
    return FIXTURES / name


@pytest.fixture(scope="session", autouse=True)
def fixtures_present() -> Iterator[None]:
    """Fails the session early when the repository's fixtures are missing."""
    if not FIXTURES.is_dir():
        pytest.fail(f"the .zmx fixtures are not at {FIXTURES}; this suite is a repository test")
    yield


@pytest.fixture()
def presets() -> taffeta.MaterialLibrary:
    """The built-in presets as shipped, so glass is dispersive."""
    return taffeta.presets()


@pytest.fixture()
def extended_catalogue() -> taffeta.MaterialLibrary:
    """The presets plus the six glasses the other fixtures name.

    The fixtures give no index hint for these, so without an entry the import has
    to refuse them. The numbers are the manufacturers' published `n_d`/`V_d`, the
    same ones `crates/taffeta/tests/import.rs` uses.

    The external OpticsLab Cooke fixtures literally name ``GLAS SK16``. The
    presets carry only ``N-SK16`` and never alias ``SK16`` to it, so this
    catalogue adds the classic SK16 Sellmeier fit as an explicit test-local
    exact entry (standing in for a loaded classic catalogue such as Schott's
    AGF); the Rust import tests use the same entry.
    """
    catalogue = taffeta.presets()
    classic = taffeta.parse_agf_text(
        "CC test-local classic SK16 entry for fixtures writing GLAS SK16\n"
        "NM SK16 2 0 1.62041 60.32 0 3 3 0\n"
        "CD 1.34317774 0.00704687339 0.241144399 0.0229005 0.994317969 92.7508526\n"
    ).library()
    sk16 = classic.get("SK16")
    assert sk16 is not None
    catalogue.insert(sk16)
    for name, nd, vd in [
        ("N-SSK2", 1.62229, 53.27),
        ("N-SK2", 1.60738, 56.65),
        ("F5", 1.60342, 38.03),
        ("L-BAL35", 1.58913, 61.14),
        ("N-SK4", 1.61272, 58.63),
        ("SF1", 1.71736, 29.51),
    ]:
        catalogue.insert_model_glass(name, nd, vd)
    return catalogue


@pytest.fixture()
def d_line_catalogue() -> taffeta.MaterialLibrary:
    """The presets with N-SK16 pinned to its d-line index.

    The published Cooke triplet's SK16 crown is modelled with the current
    N-SK16 preset. A constant index cannot smear a spot across the spectrum,
    which is what the recorded Cooke triplet numbers were produced with: the
    dispersive N-SK16 fit puts the same design 8 nm away (50.0013859 mm
    against 50.0013779 mm).
    """
    catalogue = taffeta.presets()
    catalogue.insert_index("N-SK16", 1.62041)
    return catalogue
