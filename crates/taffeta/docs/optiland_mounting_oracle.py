"""The numbers `tests/mounting.rs` compares a mounted doublet and triplet with.

Run with Optiland 0.7.1 installed in a throwaway environment, from anywhere:

    python -m venv /tmp/opti && /tmp/opti/bin/pip install optiland==0.7.1
    /tmp/opti/bin/python crates/taffeta/docs/optiland_mounting_oracle.py

Optiland knows nothing about parts or cells. This script works out where every
surface ends up, with 4x4 matrices of its own, hands Optiland the absolute
position and the three tilts of each one, and lets it trace the rays.

Conventions, as in `docs/format-1.md`:

- a tilt `(a, b)` in arcminutes leans the axis by `|(a, b)|` towards +x and +y,
- a part is decentered, then tilted about its moved datum point,
- a cemented part takes its own errors, then the bond's, then its carrier's,
- a cell is applied last.

Each printed row is `x, y, L, M` at the image for one ray. Nothing here is
imported by Taffeta; the file records how the numbers were made.
"""

import numpy as np
from optiland.materials import IdealMaterial
from optiland.optic import Optic
from optiland.rays import RealRays

WAVELENGTH_UM = 0.5875618
# The point a ray aims at in the plane z = 0, and its direction cosines L, M.
RAYS = [
    (0.0, 0.0, 0.0, 0.0),
    (3.0, 2.0, 0.0, 0.0),
    (-2.5, 4.0, 0.03, -0.05),
    (1.0, -3.5, -0.06, 0.04),
]


def shift(x=0.0, y=0.0, z=0.0):
    m = np.eye(4)
    m[:3, 3] = x, y, z
    return m


def lean(a, b):
    """The turn that leans +z by |(a, b)| arcmin towards x and y."""
    angle = np.radians(np.hypot(a, b) / 60.0)
    if angle == 0.0:
        return np.eye(4)
    towards = np.array([a, b]) / np.hypot(a, b)
    lx, ly = np.sin(angle) * towards
    about_x, about_y = -np.arcsin(ly), np.arctan2(lx, np.cos(angle))
    cx, sx, cy, sy = np.cos(about_x), np.sin(about_x), np.cos(about_y), np.sin(about_y)
    m = np.eye(4)
    m[:3, :3] = np.array([[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]]) @ np.array(
        [[1, 0, 0], [0, cx, -sx], [0, sx, cx]]
    )
    return m


def motion(datum_z, tilt=(0.0, 0.0), decenter=(0.0, 0.0), axial=0.0):
    to = shift(z=datum_z)
    return shift(z=axial) @ to @ shift(*decenter) @ lean(*tilt) @ np.linalg.inv(to)


def show(name, radii, index, z, moves, image_z):
    """Traces the rays through surfaces at `z`, each moved by its matrix."""
    optic = Optic()
    optic.surfaces.add(index=0, radius=np.inf, z=-np.inf)
    for i, (radius, height, move) in enumerate(zip(radii, z, moves)):
        place = move @ shift(z=height)
        r = place[:3, :3]
        optic.surfaces.add(
            index=i + 1,
            radius=radius,
            x=place[0, 3],
            y=place[1, 3],
            z=place[2, 3],
            rx=np.arctan2(r[2, 1], r[2, 2]),
            ry=np.arctan2(-r[2, 0], np.hypot(r[0, 0], r[1, 0])),
            rz=np.arctan2(r[1, 0], r[0, 0]),
            material=IdealMaterial(n=index[i + 1]),
            is_stop=i == 0,
        )
    optic.surfaces.add(index=len(radii) + 1, z=image_z)
    optic.wavelengths.add(value=WAVELENGTH_UM, is_primary=True)
    print(name)
    for x, y, l, m in RAYS:
        n = np.sqrt(1.0 - l * l - m * m)
        start = -10.0
        one = np.ones(1)
        rays = RealRays(
            (x + start * l / n) * one, (y + start * m / n) * one, start * one,
            l * one, m * one, n * one, one, WAVELENGTH_UM * one,
        )
        for surface in optic.surfaces.surfaces[1:]:
            rays = surface.trace(rays)
        numbers = ", ".join(f"{v[0]:.13e}" for v in (rays.x, rays.y, rays.L, rays.M))
        print(f"    [{numbers}],")


def triplet():
    z = np.cumsum([0.0, 4.0, 4.21698, 4.0, 2.17393, 4.0])
    first = motion(z[0] + 2.0, (1.2, -0.7), (0.03, -0.02), 0.05)
    second = motion(z[2], (-2.0, 1.0), (-0.01, 0.04))
    third = motion(z[4], (0.5, 1.5), (0.02, 0.01))
    # The third lens stands on the second and the second on the first, so each
    # slides along with the ones in front of it.
    slide_1, slide_2 = shift(z=0.05), shift(z=-0.03)
    cell = motion(8.0, (3.0, -2.0), (0.05, 0.02), 0.1)
    moves = [
        cell @ first,
        cell @ slide_1 @ slide_2 @ second,
        cell @ slide_1 @ slide_2 @ third,
    ]
    show(
        "TRIPLET",
        [30.0189, -63.0945, -18.2466, 31.338, 623.507, -16.4225],
        [1.0, 1.62041, 1.0, 1.62004, 1.0, 1.62041, 1.0],
        z,
        [m for m in moves for _ in range(2)],
        z[-1] + 43.5928,
    )


def doublet():
    z = np.cumsum([0.0, 7.0, 0.005, 2.5])
    carrier = motion(z[0], (1.0, -2.0), (0.03, 0.01), 0.04)
    joint = motion(z[2], (2.0, -1.0), axial=0.002)
    second = motion(z[2], decenter=(0.02, -0.01))
    moves = [carrier, carrier, carrier @ joint @ second, carrier @ joint @ second]
    show(
        "DOUBLET",
        [61.0, -44.0, -44.0, -130.0],
        [1.0, 1.5168, 1.56, 1.6727, 1.0],
        z,
        moves,
        z[-1] + 95.0,
    )


if __name__ == "__main__":
    triplet()
    doublet()
