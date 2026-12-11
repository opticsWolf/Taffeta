"""The Cooke triplet Seidel and Zernike numbers `tests/seidel_zernike.rs` is pinned to.

Run with Optiland installed in a throwaway environment, from anywhere:

    python -m venv /tmp/opti && /tmp/opti/bin/pip install optiland
    /tmp/opti/bin/python crates/taffeta-seq/docs/optiland_seidel_zernike_oracle.py

The system is the same Optiland "Tutorial 3d" Cooke triplet that
`optiland_cooke_oracle.py` rebuilds (its own `Triplet` class, the notebook's final
variable table, EPD 10 mm, fields 0/14/20°, wavelengths 0.4861/0.5876/0.6563 µm,
stop on Optiland's surface 4). This script adds the two third-order analyses.

What it prints, and the conventions the Rust test has to match:

1. **The paraxial rays.** `paraxial.marginal_ray()` and `paraxial.chief_ray()` are
   the two rays every surface sum is built from. The marginal ray starts at
   `EPD/2 = 5` mm with slope 0 (a collimated axial bundle, not the ray that fills
   the stop), and the chief ray goes through the centre of the *paraxial entrance
   pupil*, which is a paraxial image of the stop: for an infinite conjugate
   Optiland launches it at `y1 = tan θ · (z₁ − EPL)`, so its height at the stop is
   *not* zero (0.06223 mm at 20°, the pupil aberration). It is scaled to the
   system's last field, 20°, so the sums below are the 20° field's.

2. **`SeidelAberrations(optic).seidels()`** — `[S I, S II, S III, S IV, S V]`. In
   Optiland 0.6.3 these are `_sum_seidels` = `−2·n′u′·Σ (TSC, CC, TAC, TPC, DC)`
   with the transverse coefficients of `optiland/aberrations/third_order.py`, and
   they are the **negatives** of Welford's sums: Taffeta computes Welford's, so the
   Rust test asserts `taffeta == −optiland` surface by surface. The per-surface
   rows are printed too (`seidels_per_surface` is not in 0.6.3; the terms are
   re-derived here the way `seidel.py` does it).

3. **The chromatic pair.** `third_order()` returns `TAchC` and `TchC`, the
   *transverse* colour terms; `C I = TAchC·n′u′` and `C II = TchC·n′u′` are the
   sums Taffeta reports (in mm of wavefront). δn = n(short) − n(long) over the
   system's own wavelength extremes, 0.4861 and 0.6563 µm.

4. **`ZernikeOPD`** — fringe and Noll, 37 terms, `num_rings=15` (the default:
   721 hexapolar samples), `strategy="chief_ray"` (the same reference sphere
   Taffeta's `Wavefront` builds), on axis and at the full 20° field. Optiland's
   hexapolar grid has no half-step ring offset (0.6.3), Taffeta's does, and the
   OPD itself is a *traced* quantity with each code's own glass fits, so the two
   coefficient lists agree to a few parts in `1e3` of the largest coefficient —
   that is the sampling tolerance the Rust test uses, not a convergence claim.

5. **The pupil coordinates the fit uses.** Optiland fits on the normalised
   coordinates of the *traced* pupil (x − t·L, y − t·M mapped back to the
   reference sphere); Taffeta fits on the nominal pattern coordinate. The
   difference is the pupil aberration again, and it is why the two fits are not
   expected to agree to machine precision.

Nothing here is imported by Taffeta; the file records how the numbers were made.
"""

import numpy as np
from optiland import analysis, optic
from optiland.aberrations.seidel import SeidelAberrations
from optiland.wavefront import ZernikeOPD
import optiland.backend as be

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


def fmt(values):
    return "[" + ", ".join(f"{v:.12g}" for v in values) + "]"


lens = Triplet()
primary = lens.primary_wavelength

print("=== surfaces ===")
print("radii   ", fmt(be.to_numpy(lens.surfaces.radii)))
print("conic   ", fmt(be.to_numpy(lens.surfaces.conic)))
print("n primary", fmt(be.to_numpy(lens.surfaces.n(primary))))

print("\n=== paraxial rays (heights in mm, slopes after the surface) ===")
ya, ua = lens.paraxial.marginal_ray()
yb, ub = lens.paraxial.chief_ray()
ya, ua = be.to_numpy(ya).ravel(), be.to_numpy(ua).ravel()
yb, ub = be.to_numpy(yb).ravel(), be.to_numpy(ub).ravel()
print("marginal y", fmt(ya))
print("marginal u", fmt(ua))
print("chief    y", fmt(yb))
print("chief    u", fmt(ub))
print("invariant ", float(np.asarray(lens.paraxial.invariant()).item()))

print("\n=== Seidel sums, Optiland sign (negatives of Welford's) ===")
seidel = SeidelAberrations(lens)
third = seidel._third_order
third._precalculations()
N = third._N
names = ["TSC", "CC", "TAC", "TPC", "DC"]
terms = {}
for name, func in zip(
    names,
    [third._TSC_term, third._CC_term, third._TAC_term, third._TPC_term, third._DC_term],
):
    terms[name] = [float(np.asarray(func(k)).item()) for k in range(1, N - 1)]
factor = -2.0 * float(third._n[-1]) * float(np.asarray(third._ua).ravel()[-1])
print("per surface, rows S I..S V, columns Optiland surfaces 1..%d" % (N - 2))
for col in range(0, N - 2):
    row = [terms[name][col] * factor for name in names]
    print(f"  surface {col + 1}: " + fmt(row))
print("totals", fmt(be.to_numpy(seidel.seidels())))
print("  as Welford (Taffeta) sums:", fmt(-be.to_numpy(seidel.seidels())))

print("\n=== chromatic sums (Welford's C I, C II) ===")
TAchC = [float(np.asarray(third._TAchC_term(k)).item()) for k in range(1, N - 1)]
TchC = [float(np.asarray(third._TchC_term(k)).item()) for k in range(1, N - 1)]
n_last = float(third._n[-1])
u_last = float(np.asarray(third._ua).ravel()[-1])
print("per surface C I ", fmt([t * n_last * u_last for t in TAchC]))
print("per surface C II", fmt([t * n_last * u_last for t in TchC]))
print("totals C I, C II", fmt([sum(TAchC) * n_last * u_last, sum(TchC) * n_last * u_last]))

print("\n=== Zernike OPD, 37 terms, hexapolar 15 rings ===")
for label, field in [("on axis 0 deg", (0.0, 0.0)), ("full field 20 deg", (0.0, 1.0))]:
    for zernike_type in ("fringe", "noll"):
        z = ZernikeOPD(
            lens,
            field=field,
            wavelength="primary",
            num_rings=15,
            zernike_type=zernike_type,
            num_terms=37,
        )
        print(f"{label}, {zernike_type}: samples {z.num_pts}")
        print("  coeffs (waves)", fmt(be.to_numpy(z.coeffs)))
        print(f"  rms {float(np.asarray(z.rms()).item()):.12g} waves")
        # `OPD.rms` is sqrt(mean(opd**2)) with the piston in it, which a fit
        # reports separately. `Wavefront::rms_waves` is about the mean, so both
        # numbers are printed: they are the two conventions, same surface.
        _data = z.get_data(z.fields[0], z.wavelengths[0])
        _opd = be.to_numpy(_data.opd[_data.intensity > 0])
        print(f"  rms about the mean {float(np.sqrt(np.mean((_opd - _opd.mean()) ** 2))):.12g} waves")
