# Form power along the surface normal (A6 T8 study)

Branch `opticsWolf/form-power-normal`, from `ef6d8006`, 2026-12-24.

**Result.** The candidate rule Δc = 4·ΔPV·(1+w)/D², w = √(1 − (D/2R)²), is
right for a sphere. It is not right for a conic or an asphere, which need the
surface's own slope. Both are available as the opt-in `PowerRule::SurfaceNormal`.
The default stays `PowerRule::Parabolic`, as decided for 0.2.x. On the Cooke
triplet the two rules give the same yield within the sampling error.

> **2026-12-24:** figures here that use pseudo-random points were taken before those
> points got their own seed domain. The same seeds now give slightly different numbers.
> Old and new values are in the [small-items report](followup-small-items-report.md), item a.

## Derivation

Let the vertex curvature change by Δc with the vertex held, r the distance from
the axis and θ the slope angle. To first order the departure along the axis is
Δc·∂z/∂c, and along the normal Δc·∂z/∂c·cos θ.

On a sphere w(r) = √(1 − c²r²) = cos θ and ∂z/∂c = r²/(w(1+w)). At the rim,
r = D/2:

| Rule | ΔPV | Δc |
|---|---|---|
| Parabolic | Δc·D²/8 | 8·ΔPV/D² |
| Exact axial sag | Δc·D²/(4w(1+w)) | 4·ΔPV·w(1+w)/D² |
| Along the normal | Δc·D²/(4(1+w)) | 4·ΔPV·(1+w)/D² |

With ΔR = −R²Δc the last row reads |ΔPV| = |ΔR|·(1 − w), the change of the
distance between two spheres that touch at the vertex.

On a conic, v = √(1 − (1+k)c²r²) and cos θ = v/√(v² + c²r²), so along the
normal ΔPV = Δc·r²/((1+v)·√(v² + c²r²)). This is the sphere's rule only for k = 0.

## Checks

The exact height is the distance from a rim point of the old sphere, along its
normal, to the new sphere. It uses no derivative. The callout is 819 nm.

| R, mm | D, mm | w | Parabolic Δc / normal Δc | Exact height, normal rule | Exact height, parabolic rule |
|---:|---:|---:|---:|---:|---:|
| 100 | 20 | 0.9950 | 1.0025 | 818.997 nm | 821.054 nm |
| 16.4 | 12 | 0.9307 | 1.0359 | 818.980 nm | 848.387 nm |
| 10 | 16 | 0.6000 | 1.2500 | 818.967 nm | 1023.698 nm |
| 10 | 19 | 0.3122 | 1.5241 | 818.967 nm | 1248.160 nm |

The remaining 4e-5 is second order in Δc. At R = 10⁶ mm the rules agree.

**Conics**, R = 20 mm, D = 16 mm. The second column is the factor by which the
sphere's rule misses the Δc that the conic needs:

| k | Conic Δc / sphere-rule Δc | Conic Δc / parabolic Δc |
|---:|---:|---:|
| −2 | 1.2451 | 1.1932 |
| −1 | 1.1239 | 1.0770 |
| −0.5 | 1.0624 | 1.0180 |
| 0 | 1.0000 | 0.9583 |
| 0.5 | 0.9368 | 0.8977 |

For a paraboloid the correction to the parabolic rule changes sign, so using the
sphere's rule there would be worse than leaving the parabolic one. The
implementation therefore integrates ∂z/∂c·cos θ over the disc for every shape
that has a single curvature. It matches both closed forms within 1e-7.

**RMS callouts.** The departure is no longer a parabola, so h/√12 does not hold.
The rule scales on the RMS of the normal departure over the projected disc. A
40 nm share comes back as 40.000 nm at R = 16.4, D = 12 and at R = 10, D = 18.

**Cooke triplet**, 3 fringes of power on every surface. The parabolic Δc is
larger by 1.0102, 1.0023, 1.0286, 1.0041, 1.0000 and 1.0358, surface by surface.

- Paired draws without irregularity, 256 trials, paraxial focus: the standard
  deviation of the on-axis spot falls by 1.2 % and that of the 5° wavefront by
  0.7 %.
- All callouts, 39 dimensions, best axial focus, 8192 trials, the illustrative
  limits of the T2–T4 report:

| Seed | Parabolic yield | Normal yield |
|---:|---|---|
| 1 | 0.7767 ± 0.0023 | 0.7826 ± 0.0017 |
| 2 | 0.7710 ± 0.0042 | 0.7729 ± 0.0029 |

  These runs are not paired. Above 32 dimensions the strongest tolerances take
  the Sobol points, and the rule can change their order.

## Limits

- **The standard's wording is unchecked.** ISO 10110-5:2026 is the current
  edition and lists an informative annex on power deviation and radius
  tolerance. Neither its text nor that of the 2015 edition was available here.
  Neither rule should be called the standard's until someone reads it.
- "Along the normal" is what a test at normal incidence reads, such as a
  spherical-wave interferometer. A test plate viewed parallel to the axis meets
  the gap at θ and reads less by another factor w. That was derived, not tested.
- The change is one of vertex curvature with the conic constant and higher terms
  held. A best-fit sphere through the departure of an asphere is another reading.
- Optiland uses the axial sag. Comparisons with it must apply the same Δc.
- The option has a Python binding since T5, `taffeta.PowerRule`.

## Recommendation

Keep the parabolic default. It errs towards larger errors on spheres, by under
4 % on the steepest Cooke surface. Offer `SurfaceNormal` for steep spheres, about
D/R > 0.8, where the parabolic rule is off by more than 4 %. Decide on a new
default after reading the annex.

## Commands

```sh
cargo test --locked -p taffeta --test tolerance -- --nocapture power
cargo test --release --locked -p taffeta --test tolerance -- --ignored --nocapture bench_power_rule
```

All `taffeta` tests, Clippy for `taffeta` and `taffeta-py`, strict rustdoc for
`taffeta` and formatting passed. The rest of the workspace was not rerun.
