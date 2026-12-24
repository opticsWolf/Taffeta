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

Each printed row is: first reflection, second reflection, then `x, y, L, M` at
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


def ghost(lens, first, second):
    """The surfaces of one ghost: index, light in (+1) or out, reflects."""
    count = len(lens[0])
    path = [(k, 1, False) for k in range(first)]
    path.append((first, 1, True))
    path += [(k, -1, False) for k in range(first - 1, second, -1)]
    path.append((second, -1, True))
    path += [(k, 1, False) for k in range(second + 1, count)]
    return path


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


STATES = [
    PolarizationState(is_polarized=True, Ex=ex, Ey=ey, phase_x=0.0, phase_y=0.0)
    for ex, ey in [(1.0, 0.0), (0.0, 1.0)]
]

if __name__ == "__main__":
    for name, lens in [("doublet", DOUBLET), ("triplet", TRIPLET)]:
        print(name, RAYS[name])
        for first in range(len(lens[0])):
            for second in range(first):
                path = ghost(lens, first, second)
                along_x, along_y = (trace(lens, path, RAYS[name], s) for s in STATES)
                numbers = ", ".join(f"{v:.12e}" for v in (*along_x, along_y[4]))
                print(f"    ({first}, {second}, [{numbers}]),")
