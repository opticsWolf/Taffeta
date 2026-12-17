"""Which side of a surface a stack is listed from, through the binding.

A coating calls a surface's **front** its local ``-z`` side — the side a ray
travelling along local ``+z`` arrives from — and a stack is listed first layer
first. A facet's local ``+z`` is its normal, so a beam arriving from the side the
normal points to meets the back of its stack. ``CoatingSide`` names the side a
stack was written from, and these are the names and the builder calls that carry
it; the physics behind them is `crates/taffeta-waveguide/tests/coating_side.rs`,
which traces each family's own scene against the coating's own numbers.
"""

import pytest

import taffeta

#: The plate's index in these fixtures.
N_PLATE = 1.5
#: The wavelength every fixture runs at, nm.
LAMBDA_NM = 532.0


def registry() -> taffeta.MaterialRegistry:
    """The registry the stack is solved in: a low index and a high one.

    The low-index film carries a small extinction (`k = 0.03`), as the Rust
    fixture does: absorption is what makes the two sides of the stack reflect
    differently while transmitting the same power, so a side got wrong cannot hide
    behind a reciprocal answer.
    """
    materials = taffeta.MaterialRegistry()
    materials.insert(taffeta.Material.constant("SiO2", 1.46, 0.03))
    materials.insert(taffeta.Material.constant("TiO2", 2.35))
    return materials


def stack() -> taffeta.LayerStack:
    """Two different films, written air first: the listing has a side."""
    return taffeta.LayerStack([taffeta.Layer("SiO2", 120.0), taffeta.Layer("TiO2", 60.0)])


def coating() -> taffeta.Coating:
    """The stack as a coating."""
    return taffeta.Coating(stack(), registry())


def test_the_three_sides_are_named_and_repr_their_side() -> None:
    assert repr(taffeta.CoatingSide.front()) == "<CoatingSide front>"
    assert repr(taffeta.CoatingSide.back()) == "<CoatingSide back>"
    facing = taffeta.CoatingSide.facing((0.0, 0.0, 1.0))
    assert repr(facing).startswith("<CoatingSide facing (0.000, 0.000, 1.000)")
    # The same side seen from the other face of the surface.
    assert repr(taffeta.CoatingSide.front().flipped()) == "<CoatingSide back>"
    assert repr(taffeta.CoatingSide.back().flipped()) == "<CoatingSide front>"
    assert repr(facing.flipped()).startswith("<CoatingSide facing (0.000, 0.000, -1.000)")


def test_a_facing_direction_needs_a_length() -> None:
    with pytest.raises(ValueError):
        taffeta.CoatingSide.facing((0.0, 0.0, 0.0))
    with pytest.raises(ValueError):
        taffeta.CoatingSide.facing((float("nan"), 0.0, 1.0))


def test_a_facet_carries_its_side_and_keeps_its_geometry() -> None:
    normal = (0.7071067811865476, 0.0, -0.7071067811865476)
    facet = taffeta.FacetSpec((0.0, 0.0, 1.0), 3.0, 3.0, normal, (0.0, 1.0, 0.0), coating())
    # The default leaves the stack as given: the facet's own front.
    assert repr(facet.side) == "<CoatingSide front>"
    assert facet.normal[0] == pytest.approx(normal[0])
    flipped = facet.with_side(taffeta.CoatingSide.back())
    assert repr(flipped.side) == "<CoatingSide back>"
    # Nothing about the facet moves; only the side the stack is read from.
    assert flipped.normal == facet.normal
    assert flipped.in_plane == facet.in_plane
    assert flipped.center == facet.center
    # The constructor form, which is the one a design script uses.
    built = taffeta.FacetSpec(
        (0.0, 0.0, 1.0),
        3.0,
        3.0,
        normal,
        (0.0, 1.0, 0.0),
        coating(),
        side=taffeta.CoatingSide.facing(normal),
    )
    assert repr(built.side).startswith("<CoatingSide facing")


def test_a_row_carries_one_side_to_its_facets() -> None:
    normal = (0.7071067811865476, 0.0, -0.7071067811865476)
    row = taffeta.FacetRow(
        (-6.0, 0.0, 0.75),
        (1.0, 0.0, 0.0),
        1.2,
        normal,
        8.0,
        [coating(), coating()],
        side=taffeta.CoatingSide.back(),
    )
    assert repr(row.side) == "<CoatingSide back>"
    assert len(row) == 2
    assert repr(row.with_side(taffeta.CoatingSide.front()).side) == "<CoatingSide front>"


def test_the_builders_take_a_stack_per_face() -> None:
    # One stack written from the ambient side, on either face, and the unchanged
    # `coat_faces` beside it. None of these may raise, and each must build.
    air = taffeta.Material.constant("air", 1.0)
    glass = taffeta.Material.constant("plate", N_PLATE)
    slab = (
        taffeta.SlabBuilder(glass, air, 2.0)
        .size(5.0, 5.0)
        .coat_bottom(coating())
        .coat_top(coating())
        .build()
    )
    assert slab.top != slab.bottom
    # The last call per face wins, so an ideal top over `coat_faces` is a top face
    # that does not split.
    array = (
        taffeta.FacetArrayBuilder(glass, air, 2.0)
        .size(5.0, 5.0)
        .coat_faces(coating())
        .coat_top(coating())
        .build()
    )
    assert array.top != array.bottom


def test_a_mirror_carries_its_side() -> None:
    mirror = taffeta.MirrorSpec((0.0, 0.0, 2.0), 3.0, 3.0, (0.0, 45.0, 0.0))
    # The default leaves the stack as given: the mirror's own front.
    assert repr(mirror.side) == "<CoatingSide front>"
    back = mirror.with_side(taffeta.CoatingSide.back())
    assert repr(back.side) == "<CoatingSide back>"
    # The constructor form, and the coating a cascade mirror carries.
    built = taffeta.MirrorSpec(
        (0.0, 0.0, 2.0), 3.0, 3.0, (0.0, 45.0, 0.0), side=taffeta.CoatingSide.back()
    ).coating(coating())
    assert repr(built.side) == "<CoatingSide back>"


def test_a_cascade_takes_a_stack_per_face_too() -> None:
    air = taffeta.Material.constant("air", 1.0)
    glass = taffeta.Material.constant("plate", N_PLATE)
    cascade = (
        taffeta.CascadeBuilder(glass, air, 2.0)
        .size(5.0, 5.0)
        .coat_bottom(coating())
        .coat_top(coating())
        .build()
    )
    assert cascade.top != cascade.bottom


def test_the_coating_samples_differently_from_its_two_sides() -> None:
    # The premise of every test in the Rust suite, through `Coating.sample`: an
    # asymmetric stack reflects differently from its two sides and transmits the
    # same, so a side that is got wrong cannot hide.
    film = coating()
    front = film.sample(1.0, LAMBDA_NM, 1.0, 1.0, True)
    back = film.sample(1.0, LAMBDA_NM, 1.0, 1.0, False)
    assert abs(front.r - back.r) > 1e-3
    assert front.t == pytest.approx(back.t, abs=1e-12)
