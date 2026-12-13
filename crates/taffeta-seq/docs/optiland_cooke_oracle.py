"""The Cooke triplet numbers `tests/optiland_cooke.rs` is pinned to.

Run with Optiland installed in a throwaway environment, from anywhere:

    python -m venv /tmp/opti && /tmp/opti/bin/pip install optiland
    /tmp/opti/bin/python crates/taffeta-seq/docs/optiland_cooke_oracle.py

The system is Optiland's own "Tutorial 3d" Cooke triplet
(`.references/Optiland/docs/examples/Tutorial_3d_Optimization_Case_Study_Cooke_Triplet.ipynb`)
rebuilt the way the notebook's `Triplet` class builds it, then pointed at the
variable table the notebook prints after its last optimisation. With Optiland
0.6.3 this prints the tutorial's published RMS table to four decimals, which is
what makes it the oracle for the Rust test:

    on axis   0.030734 / 0.031217 / 0.033423 mm at 0.4861 / 0.5876 / 0.6563 um
    0.7 field 0.022238 mm, 1.0 field 0.047674 mm at 0.5876 um (published 0.02225
    and 0.04768)

plus the chief-ray height on every surface, which the Rust test also asserts.
Nothing here is imported by Taffeta; the file records how the numbers were made.
"""

import numpy as np
from optiland import analysis, optic

# The tutorial's final prescription: radius (mm), thickness (mm), glass.
RADII = [np.inf, 19.2459, -991.597, -35.6705, 23.7161, 995.722, -22.5734]
THICKNESS = [np.inf, 4.0, 2.48561, 4.0, 1.0, 4.0, 39.0944]
GLASS = [None, "SK16", None, ("F2", "schott"), None, "SK16", None]
STOP = 4  # Optiland's surface 4, the back of the F2 element: row 3 in Taffeta.
FIELDS = [0.0, 14.0, 20.0]  # degrees, y, object space
WAVELENGTHS = [0.4861, 0.5876, 0.6563]  # um, 0.5876 primary


class Triplet(optic.Optic):
    """The notebook's class, with the final prescription in place."""

    def __init__(self):
        super().__init__()
        self.surfaces.add(index=0, radius=np.inf, thickness=np.inf)
        for i in range(1, len(RADII)):
            surface = dict(index=i, radius=RADII[i], thickness=THICKNESS[i])
            if GLASS[i] is not None:
                surface["material"] = GLASS[i]
            if i == STOP:
                surface["is_stop"] = True
            self.surfaces.add(**surface)
        self.surfaces.add(index=len(RADII))  # the image plane

        self.set_aperture(aperture_type="EPD", value=10.0)
        self.fields.set_type(field_type="angle")
        for y in FIELDS:
            self.fields.add(y=y)
        for value in WAVELENGTHS:
            self.wavelengths.add(value=value, is_primary=value == 0.5876)


lens = Triplet()
primary = lens.primary_wavelength

# The tutorial's final cell: `analysis.SpotDiagram(lens)` with every default,
# i.e. 6 hexapolar rings (127 rays), all fields, all wavelengths, RMS about the
# chief ray.
spot = analysis.SpotDiagram(lens)
rms = spot.rms_spot_radius()
print("RMS spot radius, mm")
for i, field in enumerate(lens.fields.get_field_coords()):
    for j, wavelength in enumerate(lens.wavelengths.get_wavelengths()):
        angle = FIELDS[i]
        print(f"  field {angle:5.1f} deg  {wavelength:.4f} um  {rms[i][j]:.6f}")

# Chief ray heights, which is the surface-by-surface check the Rust test makes.
print("\nchief ray (Px = Py = 0), global y in mm")
for hy in [0.0, 0.7, 1.0]:
    lens.ray_tracer.trace(Hx=0.0, Hy=hy, wavelength=primary, num_rays=1)
    heights = [surface.y[0] for surface in lens.surfaces.surfaces[1:]]
    label = f"{hy * FIELDS[-1]:5.1f} deg"
    print(f"  {label}: " + " ".join(f"{y: .9f}" for y in heights))
