# P3 compound-prism acceptance

The air-spaced Schmidt–Pechan and Abbe–König builders were checked from
`dev` at `12fe08a6` in the `p3-oracle` worktree. The tests use the
repository's nominal 30 mm prescriptions at the helium d line (587.5618 nm).
The Abbe–König fixture is the air-spaced pentaprism-plus-roof build in this
repository, with two ideal mirrors in its first part.

## Independent ray oracle

The reference calculates the plane equations from the nominal dimensions and
face angles. It uses direct line-plane intersections, vector reflection and
Snell refraction, and lossless Fresnel powers. It uses the same catalogue
index as the tracer and its own optical calculations. The expected values
come from the prescription without reading the built scene's face geometry.

Each fixture traces 24 primary rays spanning three transverse positions,
both roof orders, two roof offsets per half, and axial and tilted input.
The tests compare every interface hit, outgoing direction, branch kind,
segment length, incident medium and power, plus the detector result and total
OPL. The full scalar and two orthogonal polarized trace ledgers close within
`1e-12`.

| Fixture | Max point error (mm) | Max direction error (unit vector) | Max OPL error (mm) | Max power error | Axial glass path (mm) |
|---|---:|---:|---:|---:|---:|
| Schmidt–Pechan | 1.41e-13 | 1.24e-15 | 2.84e-14 | 6.66e-16 | 67.9244023768 |
| Abbe–König | 1.87e-13 | 1.14e-15 | 5.68e-14 | 6.66e-16 | 144.8969696197 |

The Abbe–König builder previously reported 127.9264068712 mm. Its 2-D
calculation reflected at the original hypotenuse. The corrected calculation
intersects the line through the raised 90° ridge, bringing the reported glass
path into agreement with the off-ridge limiting rays. The traced solid is
unchanged.

## Joints and pupil pipeline

- At each of the four transmitting interfaces in each erector, separate
  detectors measure the primary reflected and transmitted powers. Both match
  the Fresnel oracle and the ledger closes to `1e-12`.
- A finite, equal-index cement layer preserves the transmitted position,
  direction and power of the homogeneous control. The existing cemented Amici
  regression also checks for a single shared face.
- A 1 mm air gap between index-1.5 media transmits 0.4886543006 and
  0.2694711977 at 1° and 0.25° below the 41.81031490° critical angle. The
  measured powers match the analytic incoherent sum over internal round trips.
  At 0.25° and 1° above critical, the first boundary totally reflects and the
  second is never reached. This is a geometric gap fixture.
- Both 8×8 pupils transmit all 64 samples over the 1 mm collimated launch grid.
  Sample power and OPD agree with the plane oracle. The PSF centre and the
  lag-two MTF agree with direct coherent sums and autocorrelation of the
  sampled Jones fields. At lag two, the sagittal/tangential MTF is
  0.750000000/0.739833999 for Schmidt–Pechan and
  0.750000000/0.601083490 for Abbe–König.

The acceptance results cover these named assemblies and the joint fixtures.
The [shared-face builder](../crates/taffeta-waveguide/src/assembly.rs)
accepts caller-positioned parts joined at full matching faces.

```powershell
cargo test -p taffeta --test p3_oracle --test phase6 --test catalogue --test prism_pupil --locked --offline -- --nocapture
```
