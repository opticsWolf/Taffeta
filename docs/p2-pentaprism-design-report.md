# P2 dispersive coating design and roof pentaprism

`taffeta_coatings::optimize_phase_coating` accepts a fixed sequence of
registered materials, fabrication bounds for each film, an incidence cosine
grid, and a wavelength grid. It evaluates each candidate with direct Navette
using the material indices at every wavelength. It prioritizes the requested
minimum s and p reflectance, then minimizes the worst wrapped s–p reflection
retardance. A deterministic Sobol scan and bounded coordinate refinement
return the best measured stack. The returned reflectance shows whether the
requested floor was reached.

The 25 mm roof pentaprism used the built-in dispersive N-BK7 fit, vacuum
outside, and an ideal separate reflector. The optimizer used the dispersive
bulk fits for fused silica and diamond as film models. It selected these
thicknesses from 8–150 nm bounds, in order from glass toward vacuum.

| Film | Thickness (nm) |
|---|---:|
| Fused silica | 32.7183 |
| Diamond | 72.3438 |
| Fused silica | 41.2813 |
| Diamond | 55.7031 |

Across 524–540 nm and incidence cosines within 0.004 of the nominal
49.21° roof incidence, the 81-point design grid reached a maximum
per-face retardance of `0.02416 rad` and a minimum power reflectance of one
to round-off. An interleaved set of angles and wavelengths independently
checked with direct Navette reached `0.02120 rad` and retained at least
99.9% reflection. The LUT agreed within `5e-3 rad` and `2e-3` in
amplitude on those queries.

The P1 bridge traced both primary roof orders on a 32 × 32 square pupil.
Near one-quarter cutoff at 532 nm, tangential MTF recovered from 0.456225
to 0.750000. The PSF peak relative to a unit-amplitude reference pupil
recovered from 0.707997 to 0.916784, matching the ideal roof with the
same transmitting windows. The direct and LUT pupils also recovered the
ideal MTF and PSF peak at 524 and 540 nm.

The optimized stack is an optical model using bulk film dispersions. The
reported bounds cover the sampled band and cone. Film fabrication and
deposition-dependent index changes were outside this fixture.
