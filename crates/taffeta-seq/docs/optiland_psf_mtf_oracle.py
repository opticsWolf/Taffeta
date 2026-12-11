"""The Cooke triplet PSF and MTF numbers `tests/psf_mtf.rs` is pinned to.

Run with Optiland installed in a throwaway environment, from anywhere:

    python -m venv /tmp/opti-psf && /tmp/opti-psf/bin/pip install optiland
    /tmp/opti-psf/bin/python crates/taffeta-seq/docs/optiland_psf_mtf_oracle.py

The system is the same Optiland "Tutorial 3d" Cooke triplet
`optiland_cooke_oracle.py` and `optiland_seidel_zernike_oracle.py` rebuild (the
notebook's final variable table, EPD 10 mm, fields 0/14/20°, wavelengths
0.4861/0.5876/0.6563 µm, stop on Optiland's surface 4), and like the Seidel
oracle it keeps Optiland's own model: **no clear apertures at all**, so the
only pupil there is is the EPD, and every sampled ray transmits.

What it prints, and the conventions the Rust test has to match:

1. **`ScalarFFTPSF(optic, field, 'primary', num_rays=64, grid_size=256)`** —
   the diffraction PSF. Its pupil grid is `linspace(-1, 1, 64)` on both axes
   masked to the unit disc (`psf/fft.py::_generate_pupils`), the phase is
   `exp(-1j·2π·opd)` with the OPD in **waves**, the pupil is zero-padded to
   `grid_size` and transformed, and the result is normalized by
   `sum(|pupil| > 0)²` — the peak an unaberrated unit-amplitude pupil with the
   same mask would have, so `strehl_ratio() = peak/100` is
   `peak / (transmitting samples)²`.

2. **`FFTMTF(..., num_rays=64, grid_size=256)`** — `|fft2(psf)|`, sliced from
   the DC bin outwards: rows are the **tangential** (pupil Y) direction and
   columns the **sagittal** (pupil X) one, normalized by the DC value. Its
   frequency step comes from `_get_mtf_frequency_steps`: the rim rays
   `(Px, Py) = (0, ±1)` and `(±1, 0)` are *traced*, their direction cosines
   differenced, projected onto the image surface's tangent plane, and

       f_step = n_image · |Δ cosine| / ((num_rays - 1) · λ)

   which makes the last lag of a `num_rays`-sample pupil exactly the
   diffraction cutoff `n·bandwidth/λ`. The numbers below are printed at lags
   0, 4, 8, … 60 of that axis, together with the frequency each lag is at.

3. **`GeometricMTF(..., num_rays=100, distribution='uniform', num_points=256,
   scale=False)`** — Smith's §11.9 curve: the spot diagram (a 100 × 100 grid
   masked to the disc, which is what `UniformDistribution` is) is histogrammed
   into `num_points + 1 = 257` bins of its own extent, and the modulation at
   each frequency is `|Σ_k c_k·exp(2πi·f·x_k)| / Σ_k c_k` of the bin counts
   against their centres. `scale=False` is the important flag: Optiland's
   default multiplies the curve by the diffraction limit, which is a display
   convention; Taffeta reports the transform of the spot itself, so this
   script prints the unscaled curve.

4. **What is *not* expected to agree to machine precision.** The two codes fit
   SK16/F2 with different Sellmeier coefficients (indices differing in the
   seventh digit, MILESTONE §8.2), and Optiland aims its rays with its own
   real-ray aimer while Taffeta's `AimingMode::Paraxial` launch is the exact
   paraxial one. The FFT MTF is sampled on a grid whose step is `1/(λ·F#)`
   divided by `num_rays - 1`, 63 steps across 340 cycles/mm — so a difference
   in the pupil's *fill* of a fraction of a sample moves a curve by more than
   the arithmetic does. That is the tolerance the Rust pin states.

Nothing here is imported by Taffeta; the file records how the numbers were made.
"""

import numpy as np
from optiland import optic
from optiland.mtf import FFTMTF, GeometricMTF
from optiland.psf import ScalarFFTPSF
import optiland.backend as be

# The tutorial's final prescription: radius (mm), thickness (mm), glass.
RADII = [np.inf, 19.2459, -991.597, -35.6705, 23.7161, 995.722, -22.5734]
THICKNESS = [np.inf, 4.0, 2.48561, 4.0, 1.0, 4.0, 39.0944]
GLASS = [None, "SK16", None, ("F2", "schott"), None, "SK16", None]
STOP = 4  # Optiland's surface 4, the back of the F2 element: row 3 in Taffeta.
FIELDS = [0.0, 14.0, 20.0]  # degrees, y, object space
WAVELENGTHS = [0.4861, 0.5876, 0.6563]  # um, 0.5876 primary

# The two fields the Rust test pins.
PINNED = [("on axis 0 deg", (0.0, 0.0)), ("full field 20 deg", (0.0, 1.0))]

# The pupil sampling and FFT grid of the diffraction analysis, and the lag
# indices printed: 0, 4, … 60 of the 64-lag axis.
PUPIL = 64
GRID = 256
LAGS = list(range(0, 64, 4))

# The geometric analysis' spot grid and frequency samples.
SPOT_RINGS = 100
NUM_POINTS = 256
GEOMETRIC_INDICES = list(range(0, NUM_POINTS, 16))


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


def fmt(values, digits=12):
    return "[" + ", ".join(f"{float(v):.{digits}f}" for v in values) + "]"


lens = Triplet()
fields = [coord for _, coord in PINNED]
print("=== the model ===")
print("radii      ", fmt(be.to_numpy(lens.surfaces.radii)))
print("n primary  ", fmt(be.to_numpy(lens.surfaces.n(lens.primary_wavelength))))
print(f"EPD 10 mm, fields 0/14/20 deg, primary 0.5876 um, pupil {PUPIL}, grid {GRID}")
print(f"paraxial F/# {float(lens.paraxial.FNO()):.9f}, "
      f"1/(lam F/#) {1.0 / (0.5876e-3 * float(lens.paraxial.FNO())):.6f} cycles/mm")

print("\n=== ScalarFFTPSF: Strehl ratio ===")
for label, coordinate in PINNED:
    psf = ScalarFFTPSF(lens, field=coordinate, wavelength="primary",
                       num_rays=PUPIL, grid_size=GRID)
    print(f"{label}: strehl {psf.strehl_ratio():.12f}")

print("\n=== FFTMTF: tangential and sagittal at lags 0, 4, ... 60 ===")
mtf = FFTMTF(lens, fields=fields, wavelength="primary", num_rays=PUPIL, grid_size=GRID)
for index, (label, _) in enumerate(PINNED):
    tangential = be.to_numpy(mtf.freq_tang[index])
    sagittal = be.to_numpy(mtf.freq_sag[index])
    values = be.to_numpy(mtf.mtf[index][0]), be.to_numpy(mtf.mtf[index][1])
    print(f"{label}:")
    print(f"  freq_tang  {(tangential[LAGS])}")
    print(f"  freq_sag   {(sagittal[LAGS])}")
    print(f"  mtf_tang {fmt(values[0][LAGS])}")
    print(f"  mtf_sag  {fmt(values[1][LAGS])}")
    print(f"  last lag: tang {tangential[PUPIL - 1]:.6f}, sag {sagittal[PUPIL - 1]:.6f} cycles/mm")

print("\n=== GeometricMTF, scale=False: num_rings 100, uniform, 257 bins ===")
geometric = GeometricMTF(lens, fields=fields, wavelength="primary", num_rays=SPOT_RINGS,
                         distribution="uniform", num_points=NUM_POINTS, scale=False)
frequency = be.to_numpy(geometric.freq)
print(f"max_freq (paraxial) {float(geometric.max_freq):.9f} cycles/mm")
print(f"freq {fmt(frequency[GEOMETRIC_INDICES])}")
# The histogram's own extent: `be.histogram` bins the data between its minimum
# and maximum, so the bin width is this extent over 257. It is part of the answer
# (the same ray set binned finer gives a different curve), and it is where the
# two codes' spot radii differ most visibly.
for index, (label, _) in enumerate(PINNED):
    spot = geometric.data[index][0]
    x = be.to_numpy(spot.x)
    y = be.to_numpy(spot.y)
    print(f"{label}: spot x [{x.min():.9f}, {x.max():.9f}] mm, y [{y.min():.9f}, {y.max():.9f}] mm, "
          f"{x.size} rays, bins of {float((y.max() - y.min()) / 257):.9f} mm")
for index, (label, _) in enumerate(PINNED):
    tangential = be.to_numpy(geometric.mtf[index][0])
    sagittal = be.to_numpy(geometric.mtf[index][1])
    print(f"{label}:")
    print(f"  mtf_tang {fmt(tangential[GEOMETRIC_INDICES])}")
    print(f"  mtf_sag  {fmt(sagittal[GEOMETRIC_INDICES])}")
