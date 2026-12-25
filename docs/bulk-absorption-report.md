# Glass that absorbs along the path

Started from `dev` at `66b4ad16`. Off by default: without the option every result is
unchanged.

Before this, a glass cost light only at its surfaces, and inside parts pumped as laser
media. The [laser gain report](laser-gain-report.md) left the rest as a decision.

## 1. How to use it

| Where | Switch it on with |
|---|---|
| Lens systems | `SequentialSystem::with_bulk_absorption()`, Python `System.with_bulk_absorption()` |
| Scenes, traced by rays | `TraceConfig::with_bulk_absorption()`, Python `TraceConfig.with_bulk_absorption()` |
| Scenes, traced by beams | `BeamConfig::with_bulk_absorption()`, Python `BeamConfig(bulk_absorption=True)` |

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
| Beam tracer, merged and unmerged, scalar and polarized | included exactly, booked in `absorbed` |
| Coherent detector | included, with the fall of each field across the cell |
| Re-weighting tables, scalar, polarized and spectral | included, fixed at the values of the trace |
| Control variates | included; the control map must come from a trace that absorbs as well |

**Bundles stay in the four-lane packets.** Each lane adds up its `α·L` and takes one
exponential at the end. A lane that falls back to the scalar loop hands on the
absorption of the medium it is in.

**Beams stay few.** The length of a parallel beam between two planes is linear across it, so
a uniform beam becomes one whose density falls as `exp(−s·r)`, and it keeps that form at
every later surface. Two numbers per beam are all that is added, and all powers and maps
integrate the exponential in closed form. Parallel faces leave `s` as it is, so guided light
in a plate stays uniform and costs only one factor per run. Beams still merge when their `s`
agrees. `Beam::slope` and `DetectorBeam::slope` give it, in Python
`PhasedBeamResult.slopes_per_mm()`.

The speed with absorption has not been measured. On a quiet machine:

```bash
cargo test --release -p taffeta-seq --test bulk_absorption absorption_release_cost -- --ignored --nocapture
cargo test --release -p taffeta-waveguide --test beam_absorption absorption_release_cost -- --ignored --nocapture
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
| Beam density at every hit of 60 rays against the loss of the ray: plate, wedges of 7° and −11°, block with mirrors at 40°, 47° and 43°, scalar and polarized | within 1e-10 |
| Beam tracer on a plate against the bounce series, and on a wedge against its closed form | within 1e-12 |
| Merged against unmerged beams, all policies: ledger, cell maps and pupils | within 1e-9 |
| Slab fast path against the general path | within 1e-11 |
| Coherent detector against direct sums of the fields, behind a thin wedge and with crossing beams behind a dark one | within 1e-8 of the brightest cell |
| Phase integrals with a fall of up to e² across the cell against independent quadrature | within 1e-12 |
| Re-weighting tables, as traced and with other coatings, against new traces | within 1e-10 |
| Control variates with equal target and control against the beam trace | within 1e-9 |
| Control variate loop against the polarized trace | every bit equal |

Tests: `tests/bulk_absorption.rs` in `taffeta`, `taffeta-seq` and `taffeta-waveguide`,
`tests/beam_absorption.rs` in the last, unit tests in `glass_record.rs`, `beam/decay.rs` and
`beam/phase_integral/tests.rs`, and `tests/test_bulk_absorption.py`.

Two defects came up on the way:

- A polarized re-weighting table applied the reflectance of an ideal coating where the light
  is totally reflected. The table now keeps the full reflection, as the traces do. This
  happened without absorption as well.
- The loop of the control variates booked branches that end at an absorbing wall without
  their loss on the way. Only the ledger was wrong, and only since control variates take
  absorption, so no release had it.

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
6. **An absorbing rim in the slab fast path** takes its light without the loss of the last
   run. That part stands under `edge` in place of `absorbed`; the light in the detector is
   right.
7. **`pupil_power` replaces the disc by a polygon of equal area** where a footprint is not
   uniform. Uniform footprints keep the exact disc.
8. **Weight windows from `adjoint_importance` ignore the absorption.** They steer the
   sampling only, so results stay unbiased but may be noisier.
9. **A re-weighting table keeps the absorption of its trace.** Another glass or thickness
   needs a new trace. Tables for several wavelengths are traced once per wavelength.
