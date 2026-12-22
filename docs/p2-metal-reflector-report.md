# P2 silver and aluminum reflectors

`taffeta_coatings::MetalMirror` provides silver and aluminum presets for
400–700 nm. They linearly interpolate complex `n + ik` and use the Fresnel
coefficients for the incident medium and the metal. The metal is modeled as
an opaque half-space, so power entering it is booked as absorption. The
presets model unprotected metal. The fallible coating query reports wavelengths
outside the band, and infallible queries clamp finite wavelengths to its endpoints.

The optical constants come from [Johnson and Christy’s silver data](https://raw.githubusercontent.com/polyanskiy/refractiveindex.info-database/master/database/data/main/Ag/nk/Johnson.yml)
and [Rakić’s aluminum data](https://raw.githubusercontent.com/polyanskiy/refractiveindex.info-database/master/database/data/main/Al/nk/Rakic.yml).

`RoofPrismBuilder::reflector_coating` applies either preset to the pentaprism's
separate reflector. The existing builder default is an ideal mirror.
`RoofCoating::Mirror` applies the same opaque coating model to the roof pair.

## Pentaprism validation

The 25 mm dispersive N-BK7 roof pentaprism used the ideal phase-corrected roof
pair to isolate the separate reflector at 22.5°. The traced pupil power and
ellipticity matched an independent complex-admittance Fresnel calculation
at 524, 532 and 540 nm. At 532 nm the +45° input gives the following results.

| Separate reflector | Reflectance | Delivered pupil power | Absolute S₃/S₀ | Tangential MTF |
|---|---:|---:|---:|---:|
| Ideal | 1.000000 | 0.916784 | 0.000000 | 0.750000 |
| Silver | 0.976911 | 0.895617 | 0.137812 | 0.750000 |
| Aluminum | 0.878996 | 0.805849 | 0.073098 | 0.750000 |

MTF is sampled near one-quarter cutoff. A uniform reflector changes
throughput and polarization across the whole pupil, leaving its normalized
MTF at the ideal value. The PSF peak drops by the measured reflectance.
The ray ledger closes with the mirror loss in absorption. An M1c coating
override from silver to aluminum agrees with a separate aluminum beam trace
to `1e-12` per cell and Stokes component.
