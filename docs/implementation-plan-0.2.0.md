# Taffeta implementation plan 0.2.0 (drafted 2026-12-20)

This plan follows `docs/plan-2026-12.md` (the history and full designs) and
`docs/results.md` (the measured state at `7a8e073`). It does not repeat the
designs. Each item points to its section in `plan-2026-12.md` and states what
has to be true when it lands.

See the [0.2.0 worker follow-ups](implementation-0.2.0-worker-followups.md)
for implementation limits, deferred work, deviations and remaining acceptance checks.

The engine is mature. More than 1 230 tests pass, and it has exact polygon
beams (M1/M1b), M1c re-weighting, light-level maps L1–L5, hero wavelengths,
roof prisms and a Python wheel. 0.2.0 is about three things:

1. new workflows the engine cannot do yet: coherence, the optical quality of
   roof prisms, tolerancing, ghosts and export;
2. the few structural speed levers left;
3. coverage gaps, hygiene and shipping.

**Milestone boundary.** The 0.2.0 tag covers waves 1–2:
- D2, P1 and P2;
- T1;
- PGO and SIMD dispatch;
- the coverage and cleanup items.

Waves 3–4 are candidates for 0.2.x or 0.3.0:
- D1, T2–T4 and T6/T7;
- ghosts and `taffeta-export`;
- P3 and the B experiments.

They are designed here so that the order is fixed, not so that they hold up
the tag.

## Rules for every item (unchanged)

- Every new behaviour is **opt-in** unless the owner decides otherwise. Default
  digests move only with a stated reason.
- The bench protocol in `plan-2026-12.md` §"Bench protocol" applies. Run
  three times on a quiet machine and report the median with its spread.
- The gate:
  - `cargo fmt --all --check`
  - `cargo clippy --workspace --all-targets -- -D warnings`
  - `cargo test --workspace`
  - `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps`
  - `cargo check -p taffeta-py`
  - `cd viewer && cargo check --workspace`
- Each item ends with a short report in `docs/` and an amendment to `results.md`.
- Licences: Opossum is GPL-3.0, so take ideas only. pbrt-v4 and Mitsuba 3 code
  may be copied with a header comment and a NOTICE row.
- **Nothing is published to PyPI, and no CI publishing or tokens are added,
  without the owner's explicit go-ahead.**

---

## Track A: physics and analysis features

### A1. D2: coherent and partially coherent summation (opt-in)
Design: `plan-2026-12.md` §"Detector response and coherence", D2.

Implemented for polarized, unmerged M1 beams. The detector passes the fringe,
energy, isolation and coherence-limit checks below. See the
[D2 coherence report](d2-coherence-report.md) for the pupil-expander comparison
and the centroid quadrature used for crossing beams.

- Add `CoherenceMode { Incoherent (default), Coherent, PartiallyCoherent }` to
  the detector deposit.
  - **Coherent:** sum complex Jones fields per cell, carrying the optical path
    length. Beams replicated in a pupil expander then interfere.
  - **PartiallyCoherent:** weight each pair by a coherence function of the OPL
    difference, set from the source's spectral width (a laser against an LED).
- The beam solver (M1) already carries OPL and amplitude, so it is the first
  target. The stochastic tracers follow only if variance allows.
- **The incoherence boundary is fixed and never crossed.** Contributions are
  always incoherent across:
  - wavelengths;
  - points of an extended source;
  - the two orthogonal states of unpolarized light.

  Only contributions with the same wavelength, the same source point and the
  same polarization state are summed as fields.
- **Acceptance:**
  - Incoherent output stays bit-identical to today.
  - Two-beam fringe visibility matches the analytic value to 1e-12.
  - Energy is conserved on average over a fringe.
  - Orthogonal polarizations never interfere: zero fringe visibility to
    round-off.
  - PartiallyCoherent tends to Incoherent at short coherence length and to
    Coherent at long, both checked against an analytic limit.
  - The pupil-expander fixture reports fringe contrast in the eyebox for a
    laser and for an LED source.

### A2. D1: projecting sensor response (opt-in, after D2)
Design: same section, D1.

- Add a sensor model that projects the field onto the detector plane, with an
  obliquity factor and an optional polarizer or analyzer per pixel. This
  covers steep eyebox edges and polarimetric cameras.
- **Acceptance:** at normal incidence it equals today's response; an obliquity
  test case matches its closed form; a polarimetric pixel recovers a known
  Stokes input.

### A3. Roof prisms P1: pupil split and ridge width (do first in this track)
Design: `plan-2026-12.md` §"After the roof prisms", P1.

- Trace a Jones pupil through the non-sequential solid, then feed it into the
  existing `psf.rs` / `mtf.rs` adapter. Model the ridge as a finite-width
  obscuration.
- **Acceptance:**
  - Reproduce the oracle value `S₃/S₀ = 0.352472110744` from `results.md` for
    an uncoated Amici roof with a linear input.
  - The ridge's strip-mask diffraction spike matches the closed-form slit
    pattern (`plan-2026-12.md`, P1).
  - Show that the two pupil halves carry opposite s–p phase.
  - Report the MTF loss against an ideal roof, and the MTF as the ridge
    widens.

### A4. Roof prisms P2: phase-correcting coatings (opt-in, after P1)
Design: P2.

- **Go/no-go gate before any P-coating work.** Verify frustrated TIR and the
  complex-`cos θ` behaviour past the critical angle in `NavetteCoating` and
  `CoatingLut`. If evanescent fields need a fix, it lands first as its own
  change in `taffeta-coatings`, with its own tests. Only then add P-coatings
  on the roof faces.
- **Acceptance:** P1's MTF metric shows the recovery; and above the critical
  angle the LUT agrees with direct navette to the existing LUT tolerance.

### A5. Roof prisms P3: compound prisms
Design: P3.

- The air-spaced Schmidt-Pechan and Abbe-Koenig fixtures pass the ray, energy,
  critical-angle and Jones-pupil checks in the [P3 oracle report](p3-oracle-report.md).
- `taffeta_waveguide::AssemblyBuilder` joins full matching faces at bare or
  coated contacts and across air gaps. The cemented direct-vision Amici and
  both beamsplitter cubes use it.
- Cemented and air-spaced assemblies of convex parts, such as Schmidt–Pechan
  and Abbe–König.
- **Acceptance:** image orientation, deviation and the closed-path ledger
  match closed forms; a compound prism passes through P1's pupil pipeline.

### A6. Tolerancing T1 → T2–T4 → T6, then the T7 drawing sheet
Design: `plan-2026-12.md` §"Monte Carlo manufacturing tolerances from ISO 10110"
and §"ISO 10110 drawing sheet".

- **T1:** Implemented `ShiftedMaterial`, `SagDelta`,
  `SequentialSystem::perturbed`, and local break/return pairs. See the
  [T1 report](t1-perturbation-report.md) for engine tests and the Format 1
  callouts that can use those hooks.
- **T2–T4:** Map supported Format 1 callouts to perturbations, report
  unsupported callouts, and add Monte Carlo sampling with Sobol points (K2),
  compensators, and metrics with error bars.
- **T6:** inverse tolerancing, i.e. a budget from a target yield. Implemented,
  see the [T6 report](t6-inverse-tolerancing-report.md).
- **T7:** generated ISO 10110 drawing sheets. T7a P1/P2 are already in the
  schema; P3 stays on demand. **T7 depends on A8:** it renders the cross
  section through A8's 2-D SVG layout and the `svg2pdf` path, so A8's SVG
  milestone must land before T7 can finish.
- **T8 (study): form power along the surface normal.** 0.2.x keeps the
  parabolic rule Δc = 8·ΔPV/D². Check the candidate
  Δc = 4·ΔPV·(1+w)/D², w = √(1 − (D/2R)²), which measures the height along
  the normal as an interferometer does, before any change of default:
  - derive it, and compare it with exact sphere geometry from flat to steep;
  - state what it means for conics, aspheres and the RMS callout;
  - measure how the Cooke tolerance results move;
  - check the wording of ISO 10110-5 before calling a rule the standard's.

  Checked in the [T8 report](form-power-normal-report.md): right for spheres, not
  for conics and aspheres, which use their own slope. Available as the opt-in
  `PowerRule::SurfaceNormal`; the default is unchanged. The ISO wording is open.
- **Acceptance:**
  - A zero perturbation gives the nominal system bit for bit.
  - A single perturbation matches a finite-difference sensitivity.
  - The Monte Carlo yield on a Cooke triplet carries a confidence interval.

### A7. Ghost analysis (`taffeta-seq/src/analysis/ghost.rs`)
Design: `plan-2026-12.md` §"ghost analysis for lenses".

- First a paraxial screen of all N(N−1)/2 second-order ghosts, using `abcd.rs`.
  Then a real-ray pass on the top k, with ray-tube irradiance (L1/L2) for
  trustworthy peaks. Flag a ghost that focuses inside an element as a damage
  risk.
- **Acceptance:**
  - The paraxial ghost foci agree with real rays near the axis.
  - A known doublet ghost matches a reference value.
  - The full screen of a 10-surface system runs in under 1 ms.

### A8. `taffeta-export` crate
Design: `plan-2026-12.md` §"Export". Implemented except STEP, see the
[A8 report](a8-export-report.md).

- Move tessellation out of `viewer/taffeta-view` into a crate in the main
  workspace. Write GLB/glTF first, then 2-D SVG, PDF and DXF layouts, and STL.
  STEP comes later.
- Add Python and CLI entry points. The viewer then depends on the new crate,
  not the reverse.
- **Acceptance:**
  - The viewer's dependencies stay out of the engine build.
  - GLB passes the Khronos validator.
  - The tessellation error is bounded and tested.

---

## Track B: runtime speed

### B1. PGO for the published wheel (low risk, do early)
- Measured: `cargo-pgo` trained on the test suite gives +5 % to +22 % on the
  baseline x86-64 target, with no new CPU requirement.
- Add a PGO step to the wheel build scripts. Do not enable any publishing.
- **Acceptance:** the wheel bench repeats the gain; results are unchanged.

### B2. Runtime SIMD dispatch for the packet kernel

Implemented with four-lane SIMD on CPUs meeting the pulp V3 feature check and
a portable fallback. The [B2 SIMD report](b2-simd-report.md) records the
cross-dispatch tests and baseline x86-64 measurements.

- Measured: Cooke bundle 3.22–3.26× with the default SSE2 build, against 5.47×
  with `x86-64-v3` plus PGO.
- Add runtime dispatch, for example with `multiversion`, on the hot packet
  kernels, so the wheel gets the AVX2 gain without raising its baseline.
- This is also the main lever on the open **seq polarized/scalar ≤ 1.35×**
  target (1.73× on the default build, 1.46× with PGO+v3).
- **Acceptance:**
  - Results are identical across dispatch paths (the per-ray 1e-12 gate).
  - At least 4.5× on the Cooke bundle, measured with the **baseline x86-64
    wheel running on AVX2 hardware**, not with a `-C target-cpu=x86-64-v3`
    build. `scripts/pgo-v3.sh` stays the local reference to compare against.
  - Report both ratios:
    - `packet polarized / packet scalar`: the fair J1b comparison, now 1.73×
      on the default build and 1.46× with PGO+v3;
    - `packet polarized / scalar polarized`.

### B3. O1: Stokes rotation per beam
Design: `plan-2026-12.md` §"Optional: cheaper detector Stokes deposit".

- Measured deposit per 366 hits: 3.92 µs before the frame fix, 9.10 µs after
  it, 6.13 µs now.
- In the beam solver, sum Stokes per (beam, bin) in the beam's shared
  incidence basis and rotate once.
- **Acceptance:**
  - Agrees with today to round-off.
  - S0 stays bit-identical, the invariant from `736a146`.
  - The deposit cost moves measurably toward 3.92 µs.

### B4. Experiment: a hybrid wide BVH
- Measured: `obvhs` is 1.2–1.4× faster above about 250 surfaces and uses about
  half the memory (77 B per surface against 136–149). It is 3.2× slower on the
  43-surface cascade, because CWBVH orders children by octant, not by entry
  distance.
- Try a wide node test with children popped by entry distance, under
  `x86-64-v3`.
- **Go/no-go:** it must not lose on the cascade and must keep the win above
  250 surfaces. Otherwise record a no-go. It stays opt-in either way.

### B5. Tube-map raster kernel
- Measured: the ≤ 10 % target is met at 32 threads (10.0 % seq, 7.07 %
  waveguide). Single-threaded it is still 15.6 %, and 25.4 % with curvature
  uncertainty.
- Fuse the per-cell raster with the 6×6 LDLᵀ vertex fit.
- **Acceptance:** single-threaded under 10 %; maps unchanged to round-off.

### Deferred (only on demand)
- **A new M1b merging scheme for reflective arrays.** The speed-up over
  roulette is 31–39× on facet arrays, against 1741× on the 2-D plate. M1c
  already covers design search. Revisit only if single-trace wall time on
  large arrays becomes the bottleneck.

---

## Track C: coverage, hygiene and shipping

### C1. Coverage gaps

Implemented and measured in the [C1 coverage report](c1-coverage-report.md).
- **L4 ray differentials:**
  - benchmark them on a curved or freeform scene;
  - give hero-wavelength `Split` bundles per-companion footprints, so hero
    traces stop refusing differentials.
- **Hero wavelengths:** sweep N = 2, 4 and 8 (only N = 4 has been measured).
- **Roof prisms:** add wall-clock benchmarks for the Amici and the pentaprism.
- **M3 watch item:** the 256-seed bias on the 2-D plate sits at 2.90 SE against
  a 3.0 SE gate. Raise the seed count to settle it, and recheck whenever M3 is
  touched.

### C2. Doc and API cleanup
- In `plan-2026-12.md`, mark §"Display colour through navette" as done
  (`a272d66`).
- In `docs/coating-side-report.md` §3, correct the pre-swap `(front 1.70, back
  1.75)` media, or note that they predate the fix.
- Remove the `PupilSampling` alias for `PupilPattern` in `taffeta-seq`, or mark
  it deprecated in the Python layer first.

### C3. PyPI release (gated)
- `taffeta` is release-ready: all platforms, the sdist, examples, a changelog
  and `mypy --strict`.
- It waits on the owner's explicit go-ahead. Pair it with B1, and with B2 if
  B2 lands first.

---

## Not in 0.2.0 (measured diminishing returns)

- **Roulette ≥ 10× faster than deterministic on shallow or weak facet arrays.**
  It is bounded in `results.md` §16.6: 1 % RMS needs ≥ 7.9×10⁵ hits per ray.
- **RQMC on roulette draws (J2).** It gave 0.96–1.20× fewer rays, a no-go.
- **LTO and `codegen-units = 1`.** Neutral or slower; −13 % on seq scalar.
- **P4 (concave solids), wide BVH as the default, and G1–G4 laser gain.**
  These wait for a concrete design.

---

## Suggested order and parallelism

| Wave | Run in parallel | Why |
|---|---|---|
| 1 | A3 (P1), A1 (D2), B1 (PGO), C2 (cleanup) | Separate crates; P1 and D2 are the most-requested physics; PGO and cleanup are cheap |
| 2 | A4 (P2), A6 T1, B2 (SIMD dispatch), C1 (coverage) | P2 needs P1's metric; T1 unblocks tolerancing; B2 is the largest speed lever |
| 3 | A2 (D1), A6 T2–T4, A7 (ghosts), B3 (O1) | D1 after D2; ghosts reuse L1/L2 |
| 4 | A5 (P3), A6 T6/T7, A8 (export), B4/B5 experiments | Larger or exploratory items |
| Gated | C3 PyPI | Owner's go-ahead |

### File ownership per wave

**Wave 1.**
- **C2's alias removal lands before A3 branches.** C2 removes or deprecates
  `PupilSampling` in `taffeta-seq`, the crate that holds A3's `psf.rs` /
  `mtf.rs` adapter. Land that commit first and branch A3 from it. The doc
  edits in C2 can run in parallel.
- **A1** owns the waveguide detector deposit (`taffeta-waveguide`:
  `eyebox.rs` and the beam solver's deposit).
- **A3** owns the `taffeta-seq` PSF/MTF adapter and a new Jones-pupil bridge
  out of the non-sequential solid. It does not touch the waveguide.
- **B1** touches only the wheel build scripts.

**Wave 2.**
- **A6 T1** owns:
  - `taffeta-seq`'s system and launch code (`SequentialSystem::perturbed`,
    break/return pairs);
  - new types in `taffeta-core` (`ShiftedMaterial`, `SagDelta`), added beside
    the existing ones without changing their behaviour.
- **B2** owns `taffeta-seq/src/packet/` and the dispatch wrapper only. It
  relies on `taffeta-core`'s geometry and interaction paths staying stable,
  so that the per-ray 1e-12 packet-against-scalar gate does not churn.
- If T1 needs to change an existing core interaction path, land that change
  first and rebase B2 onto it.
- **A4** owns `taffeta-coatings` (the TIR gate) and the roof-face coating hook.
- **C1** adds benches and tests only.

Version bump: tag 0.2.0 once waves 1–2 are landed and `results.md` is amended.
Waves 3–4 then continue toward 0.2.x / 0.3.0.
