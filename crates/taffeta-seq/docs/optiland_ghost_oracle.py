"""The ghost numbers `tests/ghost_optiland.rs` is pinned to.

Run with Optiland 0.7.1 installed in a throwaway environment, from anywhere:

    python -m venv /tmp/opti && /tmp/opti/bin/pip install optiland==0.7.1
    /tmp/opti/bin/python crates/taffeta-seq/docs/optiland_ghost_oracle.py

Optiland has no ghost analysis. This script unfolds each ghost by hand, as a list
of surfaces with absolute positions in the order the light meets them, two of
them mirrors, and lets Optiland trace skew rays through it. Every surface carries
Optiland's own Fresnel coating, so the polarized power is Optiland's too.

One factor is added here. Optiland's intensity is `|E|^2`, and the power that
crosses a refracting surface is `|E|^2` times `n' cos(t) / (n cos(i))`. The
factor is taken from the ray directions Optiland recorded.

Each printed row is: first and second reflection, the third and fourth for a
ghost of fourth order, then `x, y, L, M` at
the image and the power for light launched along `x` and along `y`.
Nothing here is imported by Taffeta; the file records how the numbers were made.
"""

import numpy as np
from optiland.coatings import FresnelCoating
from optiland.materials import IdealMaterial
from optiland.optic import Optic
from optiland.rays import PolarizationState, PolarizedRays

WAVELENGTH_UM = 0.5875618

# Radii, indices (object to image) and gaps, the last one to the image.
DOUBLET = ([61.0, -44.0, -130.0], [1.0, 1.5168, 1.6727, 1.0], [6.0, 2.5, 95.0])
TRIPLET = (
    [30.0189, -63.0945, -18.2466, 31.338, 623.507, -16.4225],
    [1.0, 1.62041, 1.0, 1.62004, 1.0, 1.62041, 1.0],
    [4.0, 4.21698, 4.0, 2.17393, 4.0, 43.5928],
)
# One skew ray for each lens: the point it aims at in the plane z = 0, and its
# direction cosines L and M.
RAYS = {"doublet": (3.0, 6.0, 0.15, -0.25), "triplet": (0.6, 1.1, 0.05, -0.08)}


def ghost(lens, *trips):
    """The surfaces of one ghost: index, light in (+1) or out, reflects."""
    path, start = [], 0
    for first, second in trips:
        path += [(k, 1, False) for k in range(start, first)]
        path.append((first, 1, True))
        path += [(k, -1, False) for k in range(first - 1, second, -1)]
        path.append((second, -1, True))
        start = second + 1
    path += [(k, 1, False) for k in range(start, len(lens[0]))]
    return path


def show(lens, ray, *trips):
    path = ghost(lens, *trips)
    along_x, along_y = (trace(lens, path, ray, s) for s in STATES)
    numbers = ", ".join(f"{v:.12e}" for v in (*along_x, along_y[4]))
    where = ", ".join(str(trip) for trip in trips)
    print(f"    ({where}, [{numbers}]),")


def trace(lens, path, ray, state):
    radii, index, gaps = lens
    z = np.concatenate([[0.0], np.cumsum(gaps)])
    glass = [IdealMaterial(n=n) for n in index]
    optic = Optic()
    optic.surfaces.add(index=0, radius=np.inf, z=-np.inf)
    for i, (k, sense, reflects) in enumerate(path):
        far = k + 1 if sense > 0 else k
        optic.surfaces.add(
            index=i + 1,
            radius=radii[k],
            z=z[k],
            material="mirror" if reflects else glass[far],
            is_stop=i == 0,
        )
    optic.surfaces.add(index=len(path) + 1, z=z[-1])
    # Afterwards, because adding a surface rebuilds a mirror's Fresnel coating
    # from the glass on its two sides, which is the same glass.
    for i, (k, sense, _) in enumerate(path):
        near, far = (k, k + 1) if sense > 0 else (k + 1, k)
        coating = FresnelCoating(glass[near], glass[far])
        optic.surfaces.surfaces[i + 1].interaction_model.coating = coating
    optic.wavelengths.add(value=WAVELENGTH_UM, is_primary=True)

    x, y, l, m = ray
    n = np.sqrt(1.0 - l * l - m * m)
    start = -10.0
    one = np.ones(1)
    rays = PolarizedRays(
        (x + start * l / n) * one, (y + start * m / n) * one, start * one,
        l * one, m * one, n * one, one, WAVELENGTH_UM * one,
    )
    directions = [np.array([l, m, n])]
    flux = 1.0
    for i, surface in enumerate(optic.surfaces.surfaces[1:]):
        rays = surface.trace(rays)
        directions.append(np.array([rays.L[0], rays.M[0], rays.N[0]]))
        if i < len(path) and not path[i][2]:
            k, sense, _ = path[i]
            near, far = (k, k + 1) if sense > 0 else (k + 1, k)
            centre = np.array([0.0, 0.0, z[k] + radii[k]])
            normal = np.array([rays.x[0], rays.y[0], rays.z[0]]) - centre
            normal /= np.linalg.norm(normal)
            cos_in, cos_out = (abs(d @ normal) for d in directions[-2:])
            flux *= index[far] * cos_out / (index[near] * cos_in)
    rays.update_intensity(state)
    return rays.x[0], rays.y[0], rays.L[0], rays.M[0], rays.i[0] * flux


# A catadioptric telescope and a Mangin mirror, each part once: vertex z, radius,
# and the index on its -z and its +z side. A mirror has the index of a dense glass
# behind it, so that it treats s and p apart. The last number is the image's z.
MIRROR = 4.0
TELESCOPE = (
    [
        (0.0, np.inf, 1.0, 1.5168),
        (5.0, -4000.0, 1.5168, 1.0),
        (100.0, -240.0, 1.0, MIRROR),
        (15.0, -105.0, MIRROR, 1.0),
        (105.0, np.inf, 1.0, 1.5168),
        (108.0, np.inf, 1.5168, 1.0),
    ],
    {2, 3},
    120.0,
)
MANGIN = ([(0.0, -150.0, 1.0, 1.5168), (8.0, -220.0, 1.5168, MIRROR)], {1}, -118.0)
# The ghosts, as the parts the light meets. It reflects at a mirror, and wherever
# the next part is on the side it came from: these are marked with a minus sign.
WAYS = {
    "telescope": (
        TELESCOPE,
        (18.0, 9.0, 0.004, -0.007),
        [
            ["0", "1", "-2", "-3", "4", "-5", "-4", "5"],
            ["0", "-1", "-0", "1", "-2", "-3", "4", "5"],
            ["0", "1", "-2", "-3", "-4", "-3", "4", "5"],
            ["0", "1", "-2", "-3", "4", "-5", "4", "-3", "4", "5"],
            ["0", "1", "-2", "-1", "-2", "-3", "4", "5"],
        ],
    ),
    "Mangin mirror": (
        MANGIN,
        (12.0, 7.0, 0.004, -0.007),
        [["-0"], ["0", "-1", "-0", "-1", "0"], ["0", "-1", "-0", "-1", "-0", "-1", "0"]],
    ),
}


def trace_parts(system, way, ray, state):
    parts, _, image = system
    steps = [(int(name.strip("-")), name.startswith("-")) for name in way]
    optic = Optic()
    optic.surfaces.add(index=0, radius=np.inf, z=-np.inf)
    sense, media = 1, []
    for i, (k, reflects) in enumerate(steps):
        z, radius, front, back = parts[k]
        near, far = (front, back) if sense > 0 else (back, front)
        media.append((near, far))
        material = "mirror" if reflects else IdealMaterial(n=far)
        optic.surfaces.add(index=i + 1, radius=radius, z=z, material=material, is_stop=i == 0)
        sense = -sense if reflects else sense
    optic.surfaces.add(index=len(steps) + 1, z=image)
    for i, (near, far) in enumerate(media):
        coating = FresnelCoating(IdealMaterial(n=near), IdealMaterial(n=far))
        optic.surfaces.surfaces[i + 1].interaction_model.coating = coating
    optic.wavelengths.add(value=WAVELENGTH_UM, is_primary=True)

    x, y, l, m = ray
    n = np.sqrt(1.0 - l * l - m * m)
    start = -10.0
    one = np.ones(1)
    rays = PolarizedRays(
        (x + start * l / n) * one, (y + start * m / n) * one, start * one,
        l * one, m * one, n * one, one, WAVELENGTH_UM * one,
    )
    before = np.array([l, m, n])
    flux = 1.0
    for i, surface in enumerate(optic.surfaces.surfaces[1:]):
        rays = surface.trace(rays)
        after = np.array([rays.L[0], rays.M[0], rays.N[0]])
        if i < len(steps) and not steps[i][1]:
            z, radius, _, _ = parts[steps[i][0]]
            normal = np.array([0.0, 0.0, 1.0])
            if np.isfinite(radius):
                normal = np.array([rays.x[0], rays.y[0], rays.z[0] - z - radius])
                normal /= np.linalg.norm(normal)
            near, far = media[i]
            flux *= far * abs(after @ normal) / (near * abs(before @ normal))
        before = after
    rays.update_intensity(state)
    return rays.x[0], rays.y[0], rays.L[0], rays.M[0], rays.i[0] * flux


STATES = [
    PolarizationState(is_polarized=True, Ex=ex, Ey=ey, phase_x=0.0, phase_y=0.0)
    for ex, ey in [(1.0, 0.0), (0.0, 1.0)]
]

if __name__ == "__main__":
    for name, lens in [("doublet", DOUBLET), ("triplet", TRIPLET)]:
        print(name, RAYS[name])
        pairs = [(i, j) for i in range(len(lens[0])) for j in range(i)]
        for path in pairs:
            show(lens, RAYS[name], path)
    # Fourth order: the doublet again, with the triplet's flatter ray, because
    # some of these ghosts would run past a surface with the steep one.
    print("doublet, fourth order", RAYS["triplet"])
    pairs = [(i, j) for i in range(3) for j in range(i)]
    for path in pairs:
        for again in pairs:
            if again[0] > path[1]:
                show(DOUBLET, RAYS["triplet"], path, again)
    # Systems with mirrors.
    for name, (system, ray, ways) in WAYS.items():
        print(name, ray)
        for way in ways:
            along_x, along_y = (trace_parts(system, way, ray, s) for s in STATES)
            numbers = ", ".join(f"{v:.12e}" for v in (*along_x, along_y[4]))
            print(f'    ("{" ".join(way)}", [{numbers}]),')
