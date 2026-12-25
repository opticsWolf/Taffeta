# Glass that absorbs along the path

Started from `dev` at `66b4ad16`. Off by default: without the option every result is
unchanged.

Before this, a glass cost light only at its surfaces, and inside parts pumped as laser
media. The [laser gain report](laser-gain-report.md) left the rest as a decision.

## 1. How to use it

| Where | Switch it on with |
|---|---|
| Lens systems | `SequentialSystem::with_bulk_absorption()`, Python `System.with_bulk_absorption()` |
| Scenes | `TraceConfig::with_bulk_absorption()`, Python `TraceConfig.with_bulk_absorption()` |

It applies to the whole system or scene. Media without absorption then lose nothing.

A run of length `L` multiplies the light by `exp(−4πk·L/λ)`. The `k` comes from
`Material::bulk_extinction(λ)`, in Python `Material.bulk_extinction(wavelength_nm)`.

## 2. Where `k` comes from

- **Catalogue glass:** from the internal transmittance `τ` measured on a sample of
  thickness `d`, as `k = −ln τ/d · λ/4π`. It is calculated when the glass is loaded, and
  the glass files are unchanged. 2979 of the 3034 built-in files have such data. All 53
  LZOS glasses and two from CDGM do not.
- **Every other material:** the imaginary part of its index, as `nk` gives it.

`nk` of a catalogue glass stays real. Coatings refuse a complex index in front of them,
and a `k` near 1e-8 changes nothing at a surface.

Where a glass was measured at several thicknesses, the sample with the largest `τ·d` is
used at each wavelength, because the printed decimals then matter least. Rows printed as
zero are left out. Between the wavelengths `k` is linear.

## 3. What follows the option

| Part | Behaviour |
|---|---|
| Scalar, polarized, differential and bundle traces of lens systems, with their analyses | included |
| Ghost analyses, all three | included on every crossing, from the first surface on |
| Laser gain and pulses | included in the passive parts; a pumped part loses its host's absorption once |
| Scalar, polarized and hero traces of scenes, deterministic and roulette | included, booked in `absorbed` |
| Control variates | refused with an error |
| Beam tracer and re-weighting | not included; neither takes the setting |

**Bundles stay in the four-lane packets.** Each lane adds up its `α·L` and takes one
exponential at the end. A lane that falls back to the scalar loop hands on the
absorption of the medium it is in. The speed with absorption has not been measured. On a
quiet machine:

```bash
cargo test --release -p taffeta-seq --test bulk_absorption absorption_release_cost -- --ignored --nocapture
```

## 4. Checks

| Check | Result |
|---|---|
| 10 mm of N-BK7 against Schott's printed 0.292, 0.967 and 0.998 at 300, 350 and 546 nm, bare and coated | within 1.5e-3 |
| The same window in both tracers | within 1e-12 |
| Every measured row of N-BK7 against the `k` made from it | within 2.1e-3; the two printed thicknesses differ by rounding |
| Slab, folded path, virtual gap and start inside the glass against Beer and Lambert, in scalar, differential, polarized and bundle traces | within the tests' 1e-12 |
| Packets against the scalar loop, including lanes that fall back | within 1e-12 |
| Plate against the bounce series, in scalar, polarized and hero traces | passes |
| Roulette against the deterministic trace | unbiased within its error |
| A clear medium with the option on | every bit unchanged |

Tests: `tests/bulk_absorption.rs` in `taffeta`, `taffeta-seq` and `taffeta-waveguide`,
two unit tests in `glass_record.rs`, and `tests/test_bulk_absorption.py`.

## 5. Limits

1. **Outside the measured wavelengths `k` keeps its last value.** In the deep ultraviolet
   the loss is then far too small. Zero transmittance rows are left out, so this also
   holds where the data sheet says the glass is opaque.
2. **A glass without data absorbs nothing**, unless its index has a `k`.
3. **No temperature dependence.**
4. **A ray that leaves a scene through no surface** pays nothing for its last run, which
   has no length.
5. **`fresnel::power` ignores the `k` of the first medium.** For `k = 3e-6` that is
   2.5e-11.

## 6. Next step

The beam tracer, then re-weighting, then control variates:

- **Beam tracer:** each beam carries its loss and the gradient of it, because at a tilted
  facet the glass length changes linearly across the beam.
- **Re-weighting:** each stored path keeps its length in each glass, so the absorption can
  change without a new trace.
- **Control variates:** need an expectation that includes the loss, from one of the two.
