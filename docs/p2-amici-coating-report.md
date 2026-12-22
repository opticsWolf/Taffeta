# P2 Amici phase-coating recovery

`RoofPrismBuilder::roof_coating` applies a treatment to both roof faces.
`amici_roof_with_coating` exposes the same choice for the default Amici
geometry and glass. The options cover bare Fresnel reflection, the lossless
zero-retardance reference, and a caller-supplied coating with an explicit
stack side.

The fixture uses 68 nm of MgF₂ and 48 nm of TiO₂, in order from glass
toward air. Its constant design indices are 1.38 and 2.35. At 532 nm and
60° incidence the film is close to zero s–p retardance. Across 526–538 nm
and incidence cosines 0.49–0.51, the 121-point direct sweep measured a
maximum per-face retardance of `0.05318 rad`. The [TIR gate](p2-tir-gate-report.md)
pins the complex-angle behavior independently of this design. Across the same
sweep the coating LUT's maximum reflection-phase error was `4.99e-5 rad`.

The 64 × 64 P1 pupil uses a +45° world input and a zero-width ridge. Both
film models recover the ideal MTF near one-quarter cutoff (lag 16 of 63).
The pupil power in each case is about 0.917449, including the two uncoated
windows.

| Roof | S₃/S₀ | Tangential MTF |
|---|---:|---:|
| Bare | 0.352472 | 0.601083 |
| Ideal phase correction | 0 | 0.750000 |
| MgF₂/TiO₂, direct Navette | 0.003186 | 0.750000 |
| MgF₂/TiO₂, LUT | 0.003164 | 0.750000 |

This is a lossless, constant-index design fixture. The dispersive optimizer
and its pentaprism validation are described in the
[pentaprism report](p2-pentaprism-design-report.md). The separate reflector
is covered in the [metal reflector report](p2-metal-reflector-report.md).
