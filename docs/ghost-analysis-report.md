# A7: second-order ghost analysis for lenses

Built on dev at `14c503c2`. The plan is `implementation-plan-0.2.0.md` A7 and
`plan-2026-12.md` §"ghost analysis for lenses".

## Outcome

`taffeta_seq::analysis::ghost` finds where light reflected twice inside a lens
focuses, how bright it is on the image and on every surface it crosses, and
whether it focuses inside an element. It is opt-in: no existing trace or analysis
path was changed.

| Criterion | Result | Status |
|---|---|---|
| Paraxial foci agree with real rays near the axis | all 3 doublet and 15 triplet ghosts; error at 0.02 mm ray height ≤ `5.3e-8` (doublet) and `1.0e-4` (triplet) of the defocus, falling as h² | met |
| Known doublet ghost matches a reference | thin closed form to `1e-11`, thick hand-derived conjugates to `1e-11`, non-sequential trace to `1e-10` mm and `1e-12` in power | met by derivation, and since 2026-12-25 against Optiland, **not against a published number** (see below) |
| 10-surface screen under 1 ms | 45 ghosts in 22.3 µs (medians of three runs: 15.0, 22.3, 26.0) | met |
| Real-ray energy equals the coating product | all 15 triplet ghosts to `1e-12` | met |
| Focus inside an element is flagged | found at 9.302 mm, paraxial 9.310 mm | met |

The timing is for bare Fresnel surfaces, resolve and launcher included. A coated
lens adds `N + N(N−1)/2` coating queries, which is 55 for ten surfaces. That cost
was not measured.

## Extensions, 2026-12-25 (F12)

**Every ghost agrees with Optiland.** Optiland 0.7.1 has no ghost analysis, so
[`optiland_ghost_oracle.py`](../crates/taffeta-seq/docs/optiland_ghost_oracle.py)
unfolds each path by hand and traces one skew ray through it with Optiland's own
geometry, polarization and Fresnel coatings. `tests/ghost_optiland.rs` holds the
printed numbers.

| Lens | Ghosts | Worst position or direction | Worst polarized power, relative |
|---|---|---|---|
| Doublet, ray at 17° | 3 | 2.1e-11 (mm, or direction cosine) | 3.1e-13 |
| Triplet, ray at 5° | 15 | 4.5e-12 | 2.9e-13 |

This is an independent calculation, not a published one. The one published table
found still lacks its prescription.

**Polarized light: `GhostOptions::polarization`.** The field goes through every
coating of the path, and each station reports the power of that field. It matters
at steep angles. For the doublet ray above, ghost (1, 0) carries 1.99e-4 for light
polarized along `x` and 3.07e-5 along `y`, a factor of 6.5. On a plate at
Brewster's angle the ghost is all s, and the test compares it with the closed form
to 1e-12. The default is still the mean of s and p at every surface. For
unpolarized light at steep angles, average two runs with orthogonal states: at
Brewster's angle the mean at every surface comes out more than 20 % low.

The screen ignores the polarization. Its beam is centred on the axis, where every
state is half s and half p.

**Light outside the entrance pupil: `GhostOptions::beam_radius_mm`.** The stop
blocks this light on the direct path, but a ghost that reflects in front of the
stop can bring it through. A lens with its stop 10 mm behind it, lit over 3 mm
where the pupil is 1.17 mm, sends 6.6 times as much light into the ghost as the
pupil alone does. Three points to know:

- Powers are fractions of the power that enters the *pupil*, so they compare with
  the default run.
- Every lens needs its clear aperture. A surface without one passes light at any
  height.
- The edge of the light that the stop lets through is known to about half a ring
  of the pattern: 2.9 % of the power in the worst test, at 40 rings.

Defaults are bit-identical to the previous version on four analyses. A Cooke
triplet with 15 ghosts takes between 4 and 5 ms from Python, polarized or not, and
6.5 ms with a beam 1.6 times as wide as the pupil.

Python has both options as `polarization=(E_x, E_y)` and `beam_radius_mm`.

### Fourth order

Light reflected four times makes two round trips. It is off by default, because
behind ordinary coatings it is far weaker than the second order. It counts where
surfaces reflect strongly. `GhostOptions::fourth_order_top_k` turns it on, and
`GhostScreen::with_fourth_order` screens without tracing.

- **All of them are screened, few are traced.** Ten surfaces have 1695 of them. The
  best `fourth_order_top_k` by light on the image are traced. With
  `trace_internal_foci`, as many again are traced, the ones with the brightest
  estimated focus inside an element (`ScreenedGhost::internal_peak`).
- **Nothing is reported twice.** Until its third reflection the light is that of a
  second-order ghost, so foci and surfaces are given from there on only.
- **The second order is unchanged**, and so are all default results.
- `fourth_order_ghost_system` unfolds one for any other analysis.

The eight fourth-order ghosts of the doublet agree with Optiland to 3.8e-12 mm and
2.5e-13 in polarized power, and with the non-sequential engine to 1e-10 mm and 1e-12.
A thin singlet has the closed-form power `(5n − 1)(c₁ − c₂)`. The ten-surface screen
takes 0.8 ms with the fourth order and 11 µs without.

Sixth order and above is not built.

### A fault found in the non-sequential engine

The fourth-order comparison failed at first, because the *non-sequential* engine was
wrong. After a curved surface it ignored the next surface only within eight rounding
steps of the hit's own coordinates. Near a vertex at the scene's origin those are
almost zero, while the hit carries the rounding of the hop before it. The ray then met
the surface it stood on again and split once more. For 2000 rays aimed within a
millimetre of the vertex of the doublet, 1972 had such a branch, and those paths
carried 30 % of the light. The search after a curved surface now starts at 1e-8 mm at
least, a tenth of an atom's size, and no such path is left. Scenes of planes, which is
every waveguide and prism builder, use another rule and were not affected.

## Use

```rust
let analysis = GhostAnalysis::compute(&system, 1064.0, &GhostOptions::default())?;
for finding in &analysis.findings {
    println!("{:?} {:?} {:.3e} /mm2", finding.path, finding.station.site, finding.station.light.peak());
}
```

- `GhostScreen::new` runs the paraxial pass alone.
- `ghost_system` returns the unfolded sequential system of one ghost, for any
  other analysis. Launch into it with the *nominal* system's `Launcher`: when the
  stop comes after a reflection, the ghost system's own entrance pupil is a
  different one.

## How it works

**Screen.** The marginal ray that fills the nominal entrance pupil is carried
along each path with the `abcd.rs` matrices. The score is
`R_i·R_j / spot area at the image`. `R` comes from the surface's coating, asked
from the side the light arrives on, or from Fresnel on bare glass. It is taken at
the angle of the ray that splits the beam into equal areas. The spot area is never
smaller than the Airy disc, so a ghost focused on the image has a finite score.

**Real rays.** The top K ghosts are traced with a hexapolar pattern, and
`RayTubes` estimates the light on the image, on each refracting surface after the
first reflection, and on the plane of any focus inside an element.

Three choices are worth knowing:

- **The image ranking misses damage risks.** A ghost that focuses inside a lens
  can be spread thin at the image. The second pass therefore also traces every
  ghost with a paraxial focus inside an element. `trace_internal_foci: false`
  turns that off.
- **Inner surfaces need the running power.** `IrradianceSamples::trace` weights a
  hit with the throughput of the whole path. On the second mirror that would be
  low by the factor `R_j`, 25 for bare glass and far more for a coated face. The
  module follows the rays itself and keeps the power at each arrival. It passes
  those samples to the existing estimator.
- **Peaks at a focus are capped by diffraction.** Ray tubes near a focus give a
  peak that depends on the grid. In the singlet test it is 1.2e6 per mm² against
  a diffraction limit of 7.3e3. `GhostLight::peak` returns the smaller of the two,
  and both are kept.

A finding is a place to check. Irradiance is per mm² for one unit of launched
power, so multiply by the laser's power and compare with the material's damage
threshold. The module holds no thresholds. A surface is reported when the ghost is
at least as bright there as the incoming beam (`surface_concentration_limit`).

## References used

- **Thin lens.** Two inner reflections give the power `(3n − 1)(c₁ − c₂)`, so the
  ghost focuses at `f/7` for n = 1.5. J. Sasián's OPTI 696A slides ("Ghost image
  analysis", University of Arizona) state the same `(3n − 1)/(n − 1)` factor.
- **Thin cemented doublet.** Each glass between the two mirrors adds
  `2n(c_a − c_b)` to the doublet's power.
- **Thick doublet.** R = 61, −44, −130 mm; n = 1.5168, 1.6727; t = 6, 2.5 mm,
  object at infinity. The test derives the foci with `n'/s' = n/s + (n' − n)/R`
  and `1/s' = 2/R − 1/s`, signed along a fixed axis, where the engine unfolds the
  path. Distances are behind the last vertex:

  | Ghost (first, second reflection; 0-based) | Focus, mm |
  |---|---|
  | (1, 0) | 0.739825 |
  | (2, 0) | 6.684335 |
  | (2, 1) | −28.015242 |

- **Non-sequential.** `crates/taffeta/tests/ghost_oracle.rs` gives the same doublet
  to the waveguide engine, which knows nothing of ghost paths. The branch that
  reflected at the two surfaces lands on the same point with the same power, for
  three skew rays and all three ghosts.

## Incomplete or not covered

1. **No published doublet number.** The one table found (Abd El-Maksoud,
   Hillenbrand and Sinzinger, DGaO Proceedings 113, P38, 2012) is for a "doublet
   from ZEMAX sample files" and does not print the prescription, so it cannot be
   checked. Optiland has been compared since, see above.
2. **Fourth order:** done on 2026-12-25, see above. Sixth and above is not built.
3. **Refused systems:** mirrors, gratings, thin lenses, gradient media, negative
   gaps, carried or surface-local coordinate breaks, and astigmatic lenses.
   The screen also propagates coating query errors.
4. **Unpolarized only:** done on 2026-12-25, see above.
5. **Light outside the entrance pupil:** done on 2026-12-25, see above.
6. **The screen is on-axis.** `GhostOptions::field` moves the real rays only.
7. **No Python binding:** done on 2026-12-24.

## Proposed amendments to shared documents

Not applied, to keep clear of the tolerancing branch.

- **`implementation-plan-0.2.0.md`, A7:** add "Implemented for second-order ghosts
  of refracting lenses. See the [ghost analysis report](ghost-analysis-report.md).
  Open: a published doublet reference, fourth order, polarized reflectances."
- **`plan-2026-12.md`, ghost section:** note that the top k by image score is not
  enough to find damage risks, and that ghosts with an internal focus are traced
  as well.
- **`results.md`, accepted results:** add "A7 ghost analysis | 10 surfaces,
  45 ghosts | screen 22.3 µs; doublet foci against conjugates `1e-11`, against the
  non-sequential engine `1e-10` mm | accepted; no published doublet number".
- **`results.md`, open items:** the row "Ghost analysis, `taffeta-export` (GLB), …
  designed only" should drop ghost analysis.

## Files

- `crates/taffeta-seq/src/analysis/ghost.rs` (new), and its declaration and
  re-exports in `analysis/mod.rs`
- `crates/taffeta-seq/tests/ghost.rs` (new, 11 tests and one release timing)
- `crates/taffeta/tests/ghost_oracle.rs` (new)
- `docs/ghost-analysis-report.md`

Timing command:
`cargo test --release -p taffeta-seq --test ghost -- --ignored --nocapture --test-threads=1`

## Gate

- Format, clippy, `taffeta-py` and the viewer check are clean.
- Workspace tests: 1412 passed and 4 failed; doc tests: 10 passed. The same four
  fail on a clean export of `14c503c2`:
  - `taffeta` lib, `document::tests::an_off_axis_instance_keeps_its_place`
  - `taffeta` import, `a_fold_mirror_and_its_break_fold_the_axis`
  - `taffeta` phase7, `mangin_mirror_focuses_and_its_return_leg_is_exported`
  - `taffeta-seq` model, `validation_rejects_a_malformed_prescription`
- `cargo doc --workspace` with `-D warnings` fails on a bare URL in
  `taffeta-materials/src/dispersion.rs:188`, also on the clean export.
  `taffeta-seq` alone documents cleanly.
