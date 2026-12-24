# D2 coherent and partially coherent detector summation

Baseline: `db09c64` on the shared dev checkout, building on the phase-tracking
step reported in `docs/d2-beam-phase-report.md`. Scope: `taffeta-waveguide`
only. Shared `docs/results.md` and `docs/implementation-plan-0.2.0.md` were not
edited; proposed amendments for the coordinator are at the end.

## 1. What was built

New public API in `crates/taffeta-waveguide/src/beam/coherence.rs`, re-exported
from `taffeta_waveguide::beam` and the crate root:

- `CoherenceMode`:
  - `Incoherent` (default; `Default` derives to this variant),
  - `Coherent`,
  - `PartiallyCoherent { spectral_width_nm: f64 }` with the validating
    constructor `CoherenceMode::partially_coherent(width)`.
- `CoherenceDetector`: a rectangular detector-cell accumulator with
  `accumulate(scene, &PhasedBeamResult, source_point, polarization_state)`,
  `energy_map()`, `stokes_map()`, `total_energy()` and small grid getters.
- `gaussian_coherence_length_mm(wavelength_nm, spectral_width_nm)` and
  `gaussian_coherence_weight(delta_opl_mm, wavelength_nm, spectral_width_nm)`
  for the Gaussian spectral model.
- `DetectorBeamPhase::incident_direction()` exposes the world-frame arrival
  direction already known to the phased M1 tracer, so every footprint can be
  projected into the detector's common `(x, y)` frame. The rotation helper is
  the existing `eyebox::detector_axes` (inverse shortest rotation from ray to
  detector +z), the same convention as the ray eyebox Stokes map.
- `DetectorBeamPhase` now carries that direction alongside its affine optical
  path. The default `cell_map` deposit is untouched.

`CoherenceDetector` is fed one phased trace per independently phased source
point, wavelength and launch polarization state. The isolation key is
`(wavelength_nm.to_bits(), source_point, polarization_state)`; only beams with
all three fields equal can produce cross terms. Different keys add their
coherency matrices (powers) incoherently. This is the fixed incoherence boundary
from A1: wavelength, extended-source point, and the two independent states of
unpolarized light.

### Field normalization and detector cells

A beam footprint of power `P` and detector-face polygon area `A` contributes a
complex field density `E / sqrt(A)` in the common detector frame, with `|E|² =
P`. Its diagonal cell energy is therefore `|E|² * overlap / A = P * overlap / A`,
matching `beam::eyebox::cell_map` exactly. A cell's 2×2 coherency matrix is

```text
C = Σ_b  (E_b/√A_b) ⊗ (E_b/√A_b)† * overlap_b
  + Σ_{b<c, same key} [ a_b ⊗ a_c† * W_bc + a_c ⊗ a_b† * W_bc† ]
```

where `W_bc` sums `μ(ΔOPL) exp(i 2π ΔOPL / λ) * area` over the connected
polygons of cell ∩ footprint_b ∩ footprint_c. `S₀ = Tr(C)` is the energy map;
`(S₀,S₁,S₂,S₃)` are read from `C` in the common detector frame.

In `Incoherent` mode the energy cells use the exact arithmetic of `cell_map`
(same notes, loop order, overlap formula and addition order), so the default is
bit-identical. Its Stokes map is the diagonal common-frame sum with the same
area weights.

### Spectral-width partial coherence

For a Gaussian line of FWHM `Δλ` centred at `λ`, with the narrowband wavenumber
conversion `Δ(1/λ) = Δλ / λ²`,

```text
σ_ν = (Δλ / λ²) / (2 sqrt(2 ln 2))
|μ(ΔL)| = exp(-2 π² σ_ν² ΔL²) = exp(-ΔL² / (2 L_c²))
L_c = sqrt(2 ln 2) / π * λ² / Δλ
```

The carrier `exp(i 2π ΔL / λ)` is kept separately, so `W_bc` is the usual
partially coherent mutual-coherence weight. `Δλ -> 0` gives `μ -> 1`
(`Coherent`); `Δλ` large gives `μ -> 0` for non-zero path difference
(`Incoherent`). Zero path difference stays coherent at every width.

## 2. Reproducible results

Command used for the results below (debug build):

```sh
cargo test -p taffeta-waveguide --test coherence -- --nocapture
```

All 7 tests passed:

| Test | Observable | Result |
|---|---|---|
| `default_incoherent_mode_is_bit_identical_to_cell_map` | 10×2 cell map on the expansion fixture, compared with `to_bits` | every cell bit-identical to `cell_map`; default mode is `Incoherent` |
| `two_beam_fringe_visibility_matches_analytic_to_1e_12` | two-path 50/50 splitter slab, powers 1/4 and 1/16, ΔOPL 3.0 mm | visibility `0.8000000000000000` against analytic `0.8000000000000000`; `I_max = 0.5625000000000002`, `I_min = 0.0625000000000000`; errors below `1e-12` |
| `coherent_energy_is_conserved_on_average_over_a_fringe` | 16 wavelengths covering one full fringe, splitter slab | average `0.3125000000001443` against incoherent delivered `0.3125000000000001` (difference `1.44e-13`) |
| `orthogonal_polarizations_have_zero_fringe_visibility` | H + V two-launch Michelson sweep | orthogonal visibility `0.000e0`; parallel control `0.890470`; independent states give `S₀ = 1`, `S₁/S₂/S₃` below `1e-14` |
| `wavelength_source_point_and_polarization_state_stay_isolated` | same key, then differing source point, polarization tag, wavelength | same-key destructive `0.000e0`; each isolated pair `0.9999999999999998` (sum of two 0.5 beams) |
| `partial_coherence_matches_gaussian_spectral_limits` | 532 nm, Δλ = 1 nm, `L_c = 0.106072 mm`; sweep over `0 … 0.5 mm` plus both limits | closed-form `μ` check passes; path sweep max error `3.728e-13`; short-limit vs `Incoherent` `2.220e-16`; long-limit vs `Coherent` `0.0` |
| `pupil_expander_compares_laser_and_led_fringe_contrast` | wide-aperture 1-D expander (18 detector beams, 40 occupied cells), laser vs 20 nm FWHM LED | laser fringe contrast `0.741096`, LED `3.776e-16`; LED vs incoherent max cell difference `1.388e-17`; spatial map contrast laser `0.698358` vs LED/incoherent `0.707213` |

Fringe contrast in the last test is the largest cell-wise relative interference
modulation against the incoherent map,
`max |I - I_inc| / I_inc` over cells carrying energy. The plain `(max-min)/(max+min)`
spatial map contrast is also printed: it is dominated by the geometric replica
envelope and finite beam footprint, which is why the interference modulation is
the useful laser/LED contrast metric. The expander fixture uses a wide launch
and in-coupler so adjacent out-coupled replicas overlap; the support fixture's
1 mm beam is narrower than its 2.475 mm replica pitch and does not overlap.

Regression checks run on the shared checkout:
- `cargo test -p taffeta-waveguide --test beam --test beam_reweight --test pupil_expansion --test polarized --test ledger --test polarization_invariants` passed (the two ignored `#[ignore]` benches in `beam` skipped; release ignored benches were not run).
- `RUSTDOCFLAGS="-D warnings" cargo doc -p taffeta-waveguide --no-deps` passed.
- `cargo clippy -p taffeta-waveguide --all-targets -- -A clippy::useless_asref -D warnings` passed for this work. The one `useless_asref` allowance is for the concurrently modified `src/hero.rs` of another track; without that allowance clippy fails there on unrelated in-progress code. No performance bench was requested or run for D2.

## 3. Approximations and outstanding gaps

> **2026-12-24:** the [coherent detector report](coherent-detector-report.md)
> replaces points 1 and 6 and the sensor part of point 3.

1. **Cell cross-term quadrature.** Diagonal power overlap is exact polygon–cell
   area. Cross terms use the exact polygon intersection of the two footprints
   with the cell, but evaluate the optical-path difference at each connected
   overlap polygon's area centroid. The carrier is evaluated after reducing
   the path difference modulo the wavelength. For beams with the same detector phase gradient
   (parallel wavevectors, including every pair of replicated pupil-expander
   beams) the OPL difference is constant across the overlap and the result is
   exact. For beams arriving along different directions it is a midpoint
   quadrature whose error is second order in the OPL variation across a cell.
   No exact polygon-exponential integral is implemented.
2. **Spectral model.** Only a symmetric Gaussian line in wavenumber, with the
   narrowband wavelength-to-wavenumber FWHM conversion, is implemented. There is
   no tabulated/asymmetric spectrum, no supplied arbitrary coherence function,
   and no imaginary part of the spectral degree of coherence beyond the central
   carrier phase.
3. **Polarization/frame model.** The common frame is the existing
   inverse-shortest-rotation detector frame, preserving field power. D1's
   projecting sensor response, obliquity factor and analyzer are not part of
   this item; steep-angle axial-field energy remains with D1.
4. **Tracer coverage.** Only the unmerged polarized M1 beam solver
   (`trace_field_with_phase`) is supported. Merged traces have no per-beam field
   and are refused by `trace_field_with_phase`; stochastic tracers are not
   covered.
5. **Isolation tags.** Wavelength isolation is automatic from the trace.
   Source-point and polarization-state isolation are caller tags:
   `accumulate(..., source_point, polarization_state)`. Two calls with the same
   tags and wavelength are treated as mutually coherent, with each call's phase
   referenced to its own first launch vertex; a caller splitting one wavefront
   across calls must keep those references aligned. The same-phase
   source/polarization pair is deliberately not averaged or inferred from the
   Jones state: orthogonal fields have zero energy cross term even in one
   group, but their coherency matrix is still coherent (diagonal/elliptical
   Stokes) unless given independent polarization tags.
6. **Cost.** The coherent/partial accumulator retains beams and recomputes the
   cell map on each `accumulate` call. It is opt-in and was exercised on small
   fixtures only; no throughput measurement was taken. A large multi-source
   sweep would want an incremental deposit or cached evaluation.
7. **Default bit-identity scope.** `cell_map` is unchanged and the
   `Incoherent` energy map matches it bit for bit on the tested single-detector
   fixture. `CoherenceDetector::accumulate` filters footprints by its configured
   detector id, whereas `cell_map` does not; for a scene with several detector
   surfaces, the accumulator maps only its own detector.
