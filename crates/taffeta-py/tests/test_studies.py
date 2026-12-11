"""The studies: a singlet, an achromat, a slab's media and a projector.

These are `taffeta`'s builders, and each one assembles rows or a scene from a
specification. The expectations are the engine's own: a singlet's radii solve to
its focal length, an achromat's three radii achromatise a pair, and a projector's
beam angles come out as its field angles when the stop sits on the powered
surface (`crates/taffeta/tests/projector.rs`).
"""

import numpy as np
import pytest

import taffeta
from conftest import D_LINE

#: The wavelength the projection studies run at, nm.
PROJECTOR_NM = 532.0


def test_a_singlet_solves_to_its_focal_length(presets: taffeta.MaterialLibrary) -> None:
    """A 50 mm singlet's radii focus at 50 mm, and its system agrees."""
    spec = taffeta.SingletSpec(50.0, "N-BK7").bending(0.0).thickness_mm(5.0).semi_diameter_mm(12.5)
    singlet = taffeta.Singlet.design(spec, presets)
    assert singlet.front_radius_mm != 0.0
    assert singlet.front_radius_mm == pytest.approx(-singlet.back_radius_mm, rel=1e-12)
    assert singlet.back_focal_distance_mm > 0.0

    paraxial = singlet.build(presets).resolve().paraxial(D_LINE)
    assert paraxial.efl_mm == pytest.approx(50.0, abs=1e-6)

    # A plano-convex bend has one infinite radius.
    plano = taffeta.Singlet.design(taffeta.SingletSpec(100.0, "N-BK7").bending(1.0), presets)
    assert abs(plano.back_radius_mm) > 1e6 or plano.back_radius_mm == 0.0

    with pytest.raises(taffeta.TaffetaError):
        taffeta.SingletSpec(0.0, "N-BK7")
    with pytest.raises(taffeta.TaffetaError):
        taffeta.Singlet.design(taffeta.SingletSpec(50.0, "UNOBTAINIUM"), presets)


def test_an_achromat_cements_a_crown_and_a_flint(presets: taffeta.MaterialLibrary) -> None:
    """A 100 mm achromat's three radii focus at 100 mm at both ends of the band."""
    spec = taffeta.AchromatSpec(100.0, "N-BK7", "F2").semi_diameter_mm(12.5)
    achromat = taffeta.Achromat.design(spec, presets)
    radii = achromat.radii_mm
    assert len(radii) == 3
    assert radii[0] != radii[1] != radii[2]
    assert achromat.back_focal_distance_mm > 0.0

    system = achromat.build(presets).resolve()
    focusing = [system.paraxial(wavelength).bfl_mm for wavelength in (486.13, 587.56, 656.27)]
    assert all(value is not None for value in focusing)
    values = [value for value in focusing if value is not None]
    # An achromat's two ends of the band agree to much better than a singlet's.
    assert abs(values[0] - values[2]) < 0.1, f"the back focal distances are {values}"

    with pytest.raises(taffeta.TaffetaError):
        taffeta.AchromatSpec(0.0, "N-BK7", "F2")


def test_the_slab_media_are_the_plate_and_the_air(presets: taffeta.MaterialLibrary) -> None:
    """`SlabMedia.of_index` and `of_glass` name the two sides of a slab."""
    of_index = taffeta.SlabMedia.of_index(1.8)
    of_glass = taffeta.SlabMedia.of_glass(presets, "N-BK7")
    assert of_index is not None and of_glass is not None
    with pytest.raises(taffeta.TaffetaError):
        taffeta.SlabMedia.of_glass(presets, "UNOBTAINIUM")


def test_a_fold_mirror_is_a_tilted_flat_row() -> None:
    """`fold_mirror` returns a row that turns the axis."""
    for semi_diameter in (None, 10.0):
        row = taffeta.fold_mirror(45.0, semi_diameter)
        assert isinstance(row, taffeta.Row)
        assert row.radius_mm == 0.0, "a fold mirror is flat"
        assert row.thickness_mm >= 0.0, "the gap to the next row is the caller's"


def test_a_projector_becomes_a_source_at_the_in_coupler(
    presets: taffeta.MaterialLibrary,
) -> None:
    """The beam angles are the field angles, and the grid is where it was asked."""
    projector = taffeta.Singlet.design(
        taffeta.SingletSpec(60.0, "N-BK7")
        .bending(1.0)
        .thickness_mm(6.0)
        .semi_diameter_mm(8.0)
        .without_image_plane(),
        presets,
    )
    system = projector.build(presets).with_stop(0)
    fields = taffeta.FieldGroup(
        [
            taffeta.Field.angle(0.0, 0.0),
            taffeta.Field.angle(0.0, 3.0),
            taffeta.Field.angle(0.0, 6.0),
            taffeta.Field.angle(3.0, 0.0),
        ]
    )
    placement = taffeta.ProjectorPlacement((0.0, 0.0, 0.0), (0.0, 0.0, 1.0)).exit_pupil_gap_mm(6.0)
    projected = taffeta.projector_source(system, fields, PROJECTOR_NM, 2, placement)

    grid = projected.grid()
    assert grid.n_fields == 2 * 3, "the product of the distinct x and y coordinates"
    assert grid.n_wavelengths == 1
    assert grid.n_pupil == 19, "two rings of a disc: the centre plus 6 and 12"
    assert projected.exit_pupil_distance_mm == pytest.approx(6.0, abs=1e-12)
    assert projected.exit_pupil_diameter_mm > 0.0

    # The source launches 6 mm in front of the in-coupler.
    origins = grid.rays().origins()
    assert origins.shape == (19 * 6, 3)
    assert np.allclose(origins[:, 2], -6.0, atol=1e-12), "the launch plane is 6 mm out"
    assert np.allclose(np.mean(origins[:, :2], axis=0), 0.0, atol=1e-2)

    x_angles, y_angles = projected.beam_angles_rad
    assert len(x_angles) == 2 and len(y_angles) == 3
    # The stop sits on the only powered surface, so the chief ray is undeviated
    # and the beam angles are the field angles exactly.
    for field_deg, beam in [(0.0, y_angles[0]), (3.0, y_angles[1]), (6.0, y_angles[2])]:
        assert np.degrees(beam) == pytest.approx(field_deg, abs=1e-12)
    assert abs(x_angles[0]) < 1e-15
    assert np.degrees(x_angles[1]) == pytest.approx(3.0, abs=1e-12)

    degrees = projected.beam_angles_deg()
    assert np.degrees(y_angles[2]) == pytest.approx(degrees[1][2], abs=1e-12)
