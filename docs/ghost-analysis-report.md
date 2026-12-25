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

## Mirrors and gratings, 2026-12-25

`RouteAnalysis` finds the ghosts of systems that `GhostAnalysis` refuses: fold
mirrors, tilted and decentred parts, reflecting telescopes, Mangin mirrors,
gratings, thin lenses, gradient media, stops written inside the lens and
astigmatic lenses. `GhostAnalysis` and `GhostScreen` are unchanged and still refuse
these systems. Their message now names the new analysis.

```rust
let analysis = RouteAnalysis::compute(&system, 587.5618, &GhostOptions::default())?;
for ghost in analysis.of_kind(RouteKind::Reflections) {
    println!("{:?} {:?}", ghost.route.reflections(), ghost.image);
}
```

Python has it as `GhostRouteAnalysis`.

### Model and assumptions

**A ghost is a route.** Two surface numbers do not name a ghost when a surface is
passed twice. A `GhostRoute` lists every surface the light meets and what happens
there. The search walks over the gaps of the prescription in both directions.

- **One surface, one coating.** Rows at the same place with a mirror between them
  are one physical surface. It may reflect on any pass, and it has one coating.
- **One reflection can be enough.** Where a mirror sends light back, a single
  unintended reflection can reach the image. The front face of a Mangin mirror does
  this. Three reflections are counted with four.
- **A mirror acts each time.** A ghost that returns to a mirror reflects there again,
  with the reflectance of its coating at that angle.
- **Light that a mirror lets through is lost.** It is not followed.
- **Obstructions** act where the prescription has them. A secondary mirror casts a
  shadow only if a reference plane with an annular aperture stands for it. Without
  one, light that hits the secondary is also counted on the way past it.
- **Light does not go round for ever.** Between two unintended reflections, light
  uses a gap no more often than the main path does, and at least once.
  `extra_mirror_passes` raises that.
- **A stop outside its gap** (negative thickness) stands for a pupil. It acts on
  light that crosses the gap forward, and not on the way back.

**Screening uses real rays.** A tilted system has no common axis, so no paraxial
formula rates its ghosts. A coarse pattern of 127 rays goes along every route. The
score is the power over the area of the ellipse the light fills on the image, never
smaller than the Airy disc. Foci come from the best linear map between ray heights
and slopes in two planes. An astigmatic beam gets two focal lines.

**Gratings give two kinds of ghost, kept apart by `RouteKind`.** One is a double
reflection in a system with a grating. The other is light in a wrong order.

- The orders followed are those the grating lists. `unlisted_orders` adds all up to
  a limit.
- Power needs an efficiency from the grating's own model. A route whose order has
  none is listed with its place and *without a power*, after all others.
- For an order the grating does not list, an efficiency of 0 from the model counts
  as not known, because `TableEfficiency` returns 0 for orders missing from its table.
- An order that is evanescent for every ray is no route.
- Wrong orders combined with reflections are followed with
  `wrong_order_reflections`. There are many of them.
- The grating model has no reflection besides its orders, so none is followed.

**Gradient media are followed backward.** The existing integrator is used with the
ray turned round, and the result matches a closed form (below). No focus is looked
for inside a gradient, where rays are not straight. `gradient_gaps` lists these gaps.

`top_k` counts for each kind by itself, and again for routes without a power.

### Checks

**Non-sequential engine** (`crates/taffeta/tests/ghost_route_oracle.rs`). The engine
gets each part once, as a free surface, and splits every ray. All branches that reach
the detector are sorted by the surfaces they met. Every route with light must be
found there with the same rays, power and place. Every branch that is not a route
must belong to a named class of omissions. Powers are fractions of the power in the
pupil.

| System | Routes with light | Their power | Worst relative power | Worst place, mm |
|---|---|---|---|---|
| Folded triplet, turned about the beam | 15 | 5.79e-3 | 4.2e-15 | 5.2e-13 |
| Telescope: corrector, primary with hole, secondary, window | 8 | 4.11e-3 | 1.6e-15 | 1.2e-13 |
| Same, one more pass between the mirrors | 10 | 4.13e-3 | 1.6e-15 | 1.2e-13 |
| Mangin mirror | 3 | 9.96e-3 | 2.2e-16 | 2.4e-16 |
| Lens, transmission grating, plate | 247 | 0.254 | 4.4e-16 | 1.4e-14 |
| Two lenses with a tilted reflection grating | 77 | 0.153 | 1.9e-15 | 5.0e-13 |

What the lists leave out:

| System | More than two reflections | Past the rim of a part | More rounds between mirrors |
|---|---|---|---|
| Folded triplet | 7.8e-5 | 3.2e-4 | 0 |
| Telescope | 1.5e-5 | 4.8e-5 | 2.4e-5 |
| Same, one more pass | 1.5e-5 | 4.8e-5 | 0 |
| Mangin mirror | 6.5e-7 | 0 | 0 |
| Transmission grating | 5.2e-5 | 1.1e-5 | 0 |
| Reflection grating | 2.3e-5 | 1.0e-3 | 0 |

The light past a rim would hit the mount in a real instrument. The scenes have no
mounts. The two engines share the surface and coating code, so this check is about
the paths and their bookkeeping. Optiland checks the optics.

**Optiland 0.7.1.** Five ghosts of a telescope and three of a Mangin mirror, each
built by hand as its own sequence, for one skew ray and two polarizations. The mirrors
have the Fresnel coating of a dense glass, so they treat s and p apart.

| System | Worst position or direction | Worst polarized power, relative |
|---|---|---|
| Telescope | 3.9e-12 | 3.0e-13 |
| Mangin mirror | 4.1e-12 | 2.1e-13 |

**Closed forms and other tests.**

- *Fold against straight lens.* The 13 ghosts with light have the same power times
  the mirror's reflectance, once or three times (to 1e-11), and the same spot and foci.
  This holds for a scalar beam and for three polarizations, with the fold turned by 0
  and 30 degrees. A mirror with different s and p gives the ratio
  `(R_s/R_p)` to the number of passes, to 1e-6 for a thin beam. The fold also adds a
  route of its own: a few rays of a wide cone return from the mirror into the lens
  they came from.
- *Plate in front of a mirror.* All ten ghosts have the closed-form power to 1e-12
  and the closed-form place to 1e-10 mm. Their sum equals the plate's series.
- *Straight lens.* All ghosts of the triplet, fourth order included, equal those of
  `GhostAnalysis` to 1e-13 in power.
- *Grating equation.* Every order lands where it says, to 1e-10 mm. The orders of a
  lossless binary grating sum to one, with the series of the orders left out.
- *Gradient rod.* In a rod with a parabolic `n²` a ray is an exact sine. The ghost
  crosses it three times. Power agrees to 1e-11 and spot size to 1e-9, up to a
  height where the index has dropped by 1.1 %.
- *Thin lens, stop inside the lens, cylinder lens and refusals* have tests too.

**The lens analysis is unchanged.** The complete printed results of the version
before and after were compared for three lenses, each with the default options and
two others. All 670 947 bytes are equal.

### Refused or left out

Refused, with a message:

- one physical surface with two coatings or two sets of grating lines;
- one surface that lets light through on one pass and turns it on another, as in a
  beam splitter or a pancake lens: which of the two is intended is not known;
- an acting surface with a negative gap in front of it along the light, since the order in which a
  ghost meets the two is then not known (stops and reference planes may have one);
- gratings with a guided order 0, absorbing and composite surfaces;
- `route_system` through a gradient medium. The analysis itself follows such routes;
- an astigmatic system without `pupil_radius_mm`.

Left out without a message:

- light through a mirror;
- light that jumps to a surface it has no gap to, such as sky light that falls
  through the hole of a primary. That is a matter of baffles;
- five and more reflections.

Two limits to know. Every part needs its clear aperture, or sideways light meets
the unbounded surface. A fold adds routes that go back the way they came; most carry
no light and are listed last, with a score of 0.

### Faults found on the way

1. **Lost rim rays, fixed for every analysis after the merge** (`40ef41b6`, tests in
   `tests/aiming.rs`). What follows is the state before. `Launcher` started a ray 1 mm in front of
   the first vertex. If the first surface is concave to the object and its rim is
   deeper than that, rim rays start inside the glass and the trace reports a miss. For
   R = −30 mm this happens above a height of 7.7 mm. Both ghost analyses now start
   such rays further back. The other analyses lost them until `launch_geometry` in
   `aiming.rs` took the rim of the first surface into account.
2. **`schmidt_cassegrain` missed a pass; fixed after the merge.** The plate now stands in
   front of the secondary, as in a real instrument. Before, it put the corrector between
   the secondary and the primary. The light from the primary to the secondary crossed
   it there, but the prescription had no rows for that. Ghosts follow the
   prescription.

### Changes outside the ghost module

`approach::bend` and `approach::local_index` are now `pub(crate)`. The example
`python_reference_ghosts` prints the reference of the new Python test.

### Timing, not measured

No timing was run. For later:
`cargo test --release -p taffeta-seq --test ghost_routes -- --ignored --nocapture --test-threads=1`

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
3. **Refused systems:** `GhostAnalysis` refuses mirrors, gratings, thin lenses,
   gradient media, negative gaps, coordinate breaks and astigmatic lenses.
   `RouteAnalysis` takes them since 2026-12-25. What it still refuses is listed under
   [Refused or left out](#refused-or-left-out). Both report coating query errors.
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

For mirrors and gratings (2026-12-25), also not applied:

- **`results.md`, accepted results:** add "Ghosts with mirrors and gratings | five
  systems against the non-sequential engine, 350 routes | power 5e-15 relative, place
  6e-13 mm; Optiland 4.1e-12 and 3.0e-13 | accepted; not timed".
- **`results.md`, open items:** add "`Launcher` loses rim rays when the first surface
  is concave to the object and more than 1 mm deep. Fixed for ghosts only."
- **`followup-plan-0.2.x.md`:** mark ghosts of systems with mirrors, gratings and
  gradient media as done. Add as open: the launch margin above, surfaces that both
  transmit and reflect (pancake lenses, beam splitters), and the timing.
- **`plan-2026-12.md`, ghost section:** add "Mirrors and gratings: done, see the
  [ghost analysis report](ghost-analysis-report.md#mirrors-and-gratings-2026-12-25)."
- **`crates/taffeta-py/CHANGELOG.md`, added:** "`GhostRouteAnalysis` finds ghosts in
  systems with mirrors, tilts, gratings, thin lenses and gradient media, and light in
  wrong grating orders. `ghost_route_system` unfolds one. `GhostOptions` has
  `unlisted_orders`, `wrong_order_reflections` and `extra_mirror_passes`."
- **`crates/taffeta-py/CHANGELOG.md`, fixed:** "Ghost analyses keep the rim of the
  beam on a front surface that is concave to the object."

## Files

Since 2026-12-25 the module is a folder: `ghost/mod.rs`, `ghost/layout.rs` (which
ways light can take) and `ghost/route.rs` (the analysis). Its tests are
`ghost_routes.rs`, `ghost_route_screen.rs`, `ghost_route_gratings.rs`,
`ghost_route_media.rs` and `crates/taffeta/tests/ghost_route_oracle.rs`. Before:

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
