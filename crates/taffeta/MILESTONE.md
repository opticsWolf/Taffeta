# taffeta — system builders, first pass

Report of step 3 of the Taffeta plan: the builders that turn a design file, a
focal length or a waveguide recipe into systems the engines can trace. Everything
below is inside `crates/taffeta/`, plus additive changes to
`crates/taffeta-seq/src/builder.rs` (§2) and to `crates/taffeta-io`'s surface
model, which now reads Zemax `DGRATING` surfaces (§11). `taffeta-core`,
`taffeta-coatings` and `taffeta-waveguide` were not touched.

## 1. Modules and public API

| Module | What it adds |
|---|---|
| `lib.rs` | module map, re-exports of every engine (`core`, `seq`, `materials`, `io`, `coatings`, `waveguide`) and of the builders |
| `error.rs` | `Error` (`thiserror`): `Decode`, `Format`, `Io`, `Seq`, `Waveguide`, `Core`, `UnknownGlass { surface, name, suggestion }`, `InvalidParameter`; `Result` |
| `import/mod.rs` | `ImportedSystem { name, system, fields, wavelengths, primary_wavelength_index, aperture, report }`, `ImportedAperture { entrance_pupil_diameter_mm, f_number, stop_index }`, `from_model`, `from_zmx`, `from_zmx_bytes`, `from_zmx_file` |
| `import/glass.rs` | `resolve(FormatGlass, &MaterialLibrary) -> Result<ResolvedGlass, UnknownGlass>`, `GlassSource { Catalogue, ModelGlass { nd, vd }, ConstantIndex { index } }` |
| `import/report.rs` | `ImportReport { warnings }` (`push`, `surface`, `system`, `carry`, `len`, `is_empty`, `about`, `Display`), `ImportWarning { surface, line, kind, detail }`, `ImportWarningKind { UnsupportedSurfaceType, SolveNotApplied, PickupNotApplied, UnappliedOperand, IgnoredData, GlassModelled, Aperture, CoordinateBreak, FieldCoordinate, GratingOrder }` |
| `lenses.rs` | `SingletSpec` / `Singlet` (`design`, `build`), `AchromatSpec` / `Achromat` (`design`, `build`), `fold_mirror` |
| `waveguides.rs` | `SlabMedia` (`new`, `of_glass`, `of_index`), `CouplerRegion` (`new`, `azimuth_rad`, `order`, `grating`), `DiffractiveSlabSpec` (`new`, `size`, `in_coupler`, `out_coupler`, `out_coupler_region`, `walls`, `named`), `diffractive_slab`, `MirrorPlane` (`new`, `tilted`, `reflectance`, `coating`), `ReflectiveSlabSpec` (`new`, `size`, `mirror`, `cascade`, `named`), `reflective_slab` |
| `projector.rs` | `ProjectorPlacement` (`new`, `up`, `exit_pupil_gap_mm`), `ProjectorSource { grid, exit_pupil_diameter_mm, exit_pupil_distance_mm, beam_angles_rad, beam_angles_deg }`, `projector_source` |

## 2. Additive changes to `taffeta-seq`

- `Row::even_asphere(coefficients)` and `Row::is_asphere()`: the row's terms start
  at r², the ordering of `Asphere::even_coefficients`, and `SystemBuilder::build`
  turns a row with terms into an `Asphere` geometry (from the curvature, so a flat
  asphere base works too).
- `Row::thickness(thickness_mm)`: the gap after the surface, which a row built in
  advance — a fold mirror — needs to place the surface that follows it.
- `Row::grating(Grating)` and the `Grating { period_mm, order, angle_rad }` type:
  `SystemBuilder::build` turns such a row into `taffeta_core`'s
  `Diffractive::ideal`, transmitting into `order` (`Grating::new` disperses along
  local `+y`, which is where a Zemax `DGRATING` does) or reflecting into it when
  the row is also a `mirror()`. A period that is not positive and finite, and a
  grating on a `dummy()` row, are `SeqError::InvalidSurface`.

Four unit tests were added beside them (`builder::tests`, 4 tests: the
transmitted order, the reflected one, a `PassThrough`-free evanescent report and
the three refused rows). No existing behaviour changed: a row without a grating
builds exactly as before.

## 3. What the import does

- **Units.** The reader has already applied `UNIT`, so the system is in mm whatever
  the file declared. `unit_cm/in/m/mm` import to the same system (§6).
- **Rows.** The object surface becomes the `Conjugate` and the object medium; each
  later surface becomes one `Row`, so a row index is `SURF` − 1.
- **Radii, conics, aspheres.** A zero curvature is the plane the row writes as
  `0.0`. `EVENASPH` `PARM 1 … 8` are the r² … r¹⁶ coefficients and go straight
  to `Row::even_asphere`; `XOSPHERE`/`XASPHERE` terms are resolved by
  `taffeta-io` and reach `Row::even_asphere` and `Row::odd_asphere`.
- **Glasses.** Looked up in the catalogue (exact spelling first, then ASCII case
  folded; only explicit synonyms such as `SiO2` for fused silica share a
  material). The presets hold `N-BK7` and `N-SK16`, not classic `BK7`/`SK16`,
  and classic names are never aliased to their N successors: if a loaded
  catalogue has an exact classic entry it wins; otherwise the name is modelled
  from the file's `n_d`/`V_d` — a `ModelGlass` fit with a declared
  400–700 nm range — or as a constant index when only `n_d` is given, and
  reported. Neither hint: `Error::UnknownGlass` naming the glass and suggesting a
  near catalogue name. A hint that is not a possible index (`0`, negative)
  counts as absent, because OpticStudio writes zeros there; the exception is
  an unnamed `___BLANK` with no index above 1, reported as ignored data and
  left as air. A comma decimal hint such as `1,5168` is read as `1.5168`.
- **Mirrors.** `GLAS MIRROR` is `Row::mirror()`. A stack whose gaps are all
  positive folds the axis after it; a stack that writes a negative gap is a
  double pass and keeps the file's own axes (§10).
- **Gratings.** A `DGRATING` surface is `Row::grating(Grating::new(period_mm,
  order))`: the period from `PARM 1` in lines per micrometre and the order from
  `PARM 2`, both read by `taffeta-io` (§11). The row's radius and conic stay its
  substrate, so a curved grating imports as a curved one. The trace follows that
  order and nothing else, which is reported
  (`ImportWarningKind::GratingOrder`), because a `.zmx` gives no efficiency
  model for the orders either side of it.
- **Coordinate breaks.** A `COORDBRK` is not an optical row: its tilt and decenter
  are folded onto the next surface's vertex, which is where the row model applies
  a break. A break that carries a thickness of its own becomes a reference row,
  because its gap has to run along the frame the break turned. The order flag and
  the sum of several breaks onto one vertex are reported.
- **Clear apertures.** `DIAM` is the row's semi-diameter, `CLAP` replaces it with
  the file's own `Aperture`, `FLAP` marks the row for
  `SequentialSystem::solve_semi_diameters`. An annulus is reported, because
  `Aperture::contains` transmits inside the ring and a Zemax central hole is the
  other way round.
- **The pupil.** `ENPD` replaces the stop's clear semi-diameter with half of it —
  in Zemax the entrance pupil diameter is what defines the pupil — and a
  disagreement with the file's own `DIAM` is reported. `FNUM` is carried, not
  applied. A file that declares a pupil but flags no stop is reported as such.
- **The image.** A last surface that is a plane, carries no glass and is not the
  stop becomes `SurfaceRole::Image`, so `bfl()` measures from the last optical
  surface and a spot is read where the file puts the image.
- **Fields.** `FTYP 0`/`4` are angles, `FTYP 1` object heights. `FTYP 2`/`3`
  (image heights) are converted to `θ = atan(h / EFL)` with the paraxial focal
  length at the primary wavelength, and reported.
- **Never silent.** Every reader finding is carried into the report (solves,
  pickups, unapplied operands, inactive data), and so is every conversion decision.
- **Refused** with a message naming the surface: a negative thickness *before any
  reflection* (nothing has turned the light around, so the next surface would sit
  behind the ray), an infinite thickness with surfaces behind it, a glass with no
  catalogue entry and no hint, an unnamed field type, nothing after the object, no
  wavelength.

## 4. Lenses

`Singlet` and `Achromat` solve the **thick** system: thin-lens curvatures from the
bending (Coddington's shape factor) or from the achromatic condition
`φ₁/V₁ + φ₂/V₂ = 0`, then one uniform scale of every curvature (which leaves the
bending alone) until the paraxial focal length of the real stack is the target. The
scale is seeded in closed form — the `C` element of the product is a polynomial in
the scale — and finished by Newton on the real system; a residual worse than
1e-10 relative is an error, not a lens. `build` appends an image plane at the
paraxial focus when that focus is real. Both check the semi-diameter against the
edge thickness.

`fold_mirror(turn_deg, semi_diameter_mm)` is a flat mirror whose tilt is
`(180 − turn)/2`, so `90` is the classic 45° fold and `180` a normal-incidence
retroreflection.

## 5. Waveguides

`diffractive_slab` fills a `SlabBuilder` with an in-coupler patch and one or more
out-coupler patches (footprint, centre, azimuth, order, efficiency) on the two
faces, plus the edge walls; it refuses a patch that reaches outside its face, since
no ray would ever meet it. `reflective_slab` fills a `CascadeBuilder` with the
mirror planes; `ReflectiveSlabSpec::cascade` places `n` parallel 45° splitters on a
pitch with `equal_output_reflectances(n)`, so every out-coupled beam carries `1/n`.
A mirror coat can be any `taffeta_coatings` stack.

## 6. Fixtures

Every `.zmx` in `crates/taffeta-io/tests/fixtures` through
`import::from_zmx_file`, with the catalogue the tests use (the presets plus the six
glasses the fixtures name without a hint). EFL is `taffeta-seq`'s paraxial value at
the primary wavelength; *findings* is how many entries the report has. All
eighteen import, which is what `every_fixture_imports_or_fails_with_a_named_reason`
pins by name.

| File | Rows, stop | Fields, λ | EFL (mm) | Findings |
|---|---|---|---|---|
| `asphere_iso_8859_1.zmx` | 3, 0 | 12, 1 | 31.299926 | 26 |
| `circular_aperture_example_with_aperture.zmx` | 23, 10 | 3, 3 | 18.544147 | 125 |
| `cooke_triplet_benchmark.zmx` | 7, 3 | 3, 3 | 53.433477 | 1 |
| `cooke_triplet_f4_5.zmx` | 7, 3 | 3, 3 | 50.021351 | 1 |
| `double_gauss_f2_0.zmx` | 12, 5 | 3, 3 | 50.002163 | 1 |
| `flat_transmission_grating.zmx` | 4, 2 | 3, 3 | — (afocal) | 30 |
| `inactive_wavelengths.zmx` | 2, 0 | 1, 1 | — (afocal) | 1 |
| `lens1.zmx` | 8, 4 | 3, 3 | 25.010630 | 3 |
| `lens2.zmx` | 3, 0 | 1, 1 | 22.499351 | 6 |
| `lens_floa.zmx` | 4, 2 | 1, 1 | 20.210667 | 3 |
| `lens_offset_aperture.zmx` | 2, 0 | 1, 1 | — (afocal) | 4 |
| `one_mirror_up_45deg.zmx` | 5, 1 | 1, 1 | — (afocal) | 36 |
| `plano_convex_100mm.zmx` | 3, none | 1, 1 | 99.999994 | 1 |
| `simple_fold_mirror_up.zmx` | 7, 1 | 1, 1 | — (afocal) | 54 |
| `unit_cm.zmx`, `unit_in.zmx`, `unit_m.zmx`, `unit_mm.zmx` | 2, none | 1, 1 | 65.240431 | 1 |

The one finding the four `unit_*` files share is the entrance pupil diameter with
no stop flag to attach it to; the others' findings are their solves, pickups,
`MIRR`/`SLAB`/`POPS` records and modelled glasses, none of them silent.
`crates/taffeta/tests/fixtures/fold_mirror_90deg.zmx` is written for this crate: a
45° break, a mirror and an image 20 mm along the folded axis.

## 7. Evidence

**The import traces what the file says.** The Cooke triplet fixture's EFL is
50.02135050591799 mm and the Double Gauss's 50.002162605980374 mm, each within
1e-9 relative of the test's *own* y–nu trace of the same file — written out in
`tests/import.rs`, sharing no code with the conversion or with `taffeta-seq`'s
paraxial model. `plano_convex_100mm.zmx` lands at 99.9999943641899 mm, i.e. 100 mm.
The four `unit_*` files import to one system: same curvatures, thicknesses,
asphere sags at three heights and EFL, to 1e-12 relative. `N-BK7` and `n-bk7`
reach the catalogue rather than being modelled, i.e. the lookup is
case-insensitive. Classic `BK7`/`bk7` is not a preset and is never an alias of
`N-BK7`: with no hints it is refused, and with hints it is modelled under its
own classic name (the same rule the `SK16` test exercises).

**Against `taffeta-seq`'s presets.** Neither fixture is the preset's prescription,
so the comparison is a difference in design and not a precision check:
`cooke_triplet_f4_5.zmx` is OpticsLab's f/4.5 Cooke — published SK16/F2 glasses,
with SK16 modelled by the current N-SK16 preset — other radii and thicknesses —
at 50.021 mm against the preset's 50.00138590456503 mm (50.001377893984 with
N-SK16 pinned to its d-line index, the number `MILESTONE.md` records): 0.04 %
apart, 400 000 times the 1e-9 tolerance, and the test asserts both bounds so the
comparison cannot go vacuous.
`double_gauss_f2_0.zmx` is a 50 mm f/2.0 design in N-SSK2/N-SK2/F5/N-SK16, while
the preset is the 100.2 mm f/1.7 Lautenbacher design in S-LAM3/S-BAH11/N-SF5: the
ratio is a half (0.499).

**The grating diffracts where the grating equation says.** The fixture's axial
chief ray at 587 nm leaves the `DGRATING` surface along
`(0, −0.1174, 0.9930847093778054)`: `sin θ = −0.587/5` for a 5 µm period in order
−1, and that vector is the one Optiland's own test of the same design records
(`(0, −0.1174, 0.9930847094)`, `tests/test_grating.py`), an implementation that
shares no code with this one. Its image lands at −3.5465252528222186 mm, which is
`30 · tan(asin(−0.1174))` to 1e-12; the 10° field's lands at 1.6901210986431563 mm
against `30 · tan(asin(sin 10° − 0.1174))`, to the aimer's 1e-9 mm residual. The
grating equation itself, `n₂ sin θ₂ − n₁ sin θ₁ = m λ / d` read off the records,
holds to 1e-12 at 486.1327, 587 and 656.2725 nm for all three fields, which is
also the check that the density is per micrometre and the dispersion is in `y`.

**Lenses.** Six singlets (equiconvex ±, plano-convex both ways, a meniscus, a fast
flint) and four achromats (two glass pairs, both signs of focal length) hit their
focal length to 1e-9 relative as `taffeta-seq`'s paraxial trace measures it — three
orders inside the 1e-6 requirement — and the back focal distance the builder
reports is the engine's to 1e-9. The N-SK16/F2 achromat's F–C focal shift is
0.1065 mm against 1.6472 mm for a same-power N-SK16 singlet (6.5 %), which is
the secondary spectrum the cement leaves.

**Waveguides.** The diffractive slab's faces are grating regions, its aperture is
the plate outline, and a trace through it closes its ledger to 1e-12. The
three-mirror cascade's reflectances are 1/3, 1/2, 1 and one ray's ledger closes to
1e-12.

**Lens + waveguide.** A 60 mm plano-convex N-BK7 projector, its stop on the front
surface, gives a source of 3 fields × 19 pupil points (a 16 mm exit pupil sampled
by two rings) at the in-coupler of a 1 mm, n = 1.8 diffractive slab with a 380 µm
period. The 57 rays trace through the plate with every ledger closing to 1e-12,
and the eyebox books exactly what the traces delivered: `closes(1e-12, …)` and
`outside() == 0`. 0.848 of the projector's flux reaches the eye plane — 0.878 for
the axial field and 0.825 at 2°, 19 of 64 bins lit — which is the *through* flux
as well as the out-coupled beams, because this fixture's eye plane sits above the
whole plate and sees both; the assertion is only that the study is a closed,
non-zero energy book, not that the fixture is an efficient combiner. A field the
lens cannot carry is an error naming it, and the source's pupil grid is the paraxial
exit pupil rather than a guess.

## 8. Tests

| Suite | Tests |
|---|---|
| `crates/taffeta/tests/import.rs` | 17 |
| `crates/taffeta/tests/grating.rs` (new, §11) | 4 |
| `crates/taffeta/tests/lenses.rs` | 8 |
| `crates/taffeta/tests/waveguides.rs` | 8 |
| `crates/taffeta/tests/projector.rs` | 5 |
| `taffeta-seq` `builder::tests` | 7 |
| `taffeta-seq` `system::tests` (new, §10) | 5 |
| `taffeta-seq` `paraxial::tests` | 5 |
| `taffeta-seq` `trace::tests` | 5 |
| doc test in `lib.rs` | 1 |

`cargo test -p taffeta -p taffeta-seq -p taffeta-io` and
`cargo clippy -p taffeta -p taffeta-seq --all-targets` pass; the crate's docs build
without warnings (`cargo doc -p taffeta --no-deps`).

## 9. What is not here

- **Polarization and coatings on imported glasses**: an imported system carries
  materials and geometry; a coating named by `COAT` is reported as an unapplied
  operand rather than looked up.
- **Zemax solvers**: a `DIAM` solve is preserved and reported, not solved, apart
  from `FLAP` (which is exactly the footprint solve). A "marginal ray height" solve
  on a radius would need the solve engine the plan puts later.
- **Backward propagation**: a double pass is modelled when the file spells its
  return legs the Zemax way — negative gaps and the return breaks it needs (§10).
  A prescription that mixes the two spellings in one stack is refused rather than
  guessed at, and a return path with no mirror to turn the light is still an
  error.
- **Freeform imports**: `TOROIDAL`, `BICONIC`, `ZERNIKE`, `QCON` and `QBFS` import
  as their conic base, with a finding.
- **Grating efficiency**: an imported grating is ideal — every photon goes into the
  order the file names, and the orders either side of it are not traced (§11). A
  `DGRATING`'s grating profile, blaze and polarization dependence are not in a
  `.zmx` surface record, so they are not modelled.
- **The combined study is a fixture, not a design**: the projector is a singlet and
  the slab a flat two-region plate. Uniformity across the eyebox, graded
  out-couplers and a real projector prescription are the next steps' business.

## 10. Return paths (double passes)

The refusal that §3 and §9 used to record is gone: a mirror that sends the light
back through the surfaces it came through is a prescription, not an error.

**The sign convention.** A thickness is a *signed* distance, and the sign says
which spelling the stack is written in.

- All gaps non-negative: the *folded* spelling. A mirror turns the axis and the
  gap after it is positive, running along the reflected direction; the light
  always travels along the local `+z` of every surface it meets. This is the
  geometry `fold_mirror_90deg.zmx` records and nothing about it changed.
- At least one negative gap: the *as written* spelling, which is Zemax's. The
  stack keeps the axes its rows are placed on — a break composes on the frame
  carried from the previous surface, and a gap runs along the local `+z` of the
  surface it leaves — so after a reflection the light runs the other way and a
  return leg is written with negative gaps. The surfaces on it are
  `ResolvedSurface::reversed`: the ray meets them against their own local `+z`.
- A negative gap is refused where nothing has turned the light around yet, and a
  stack that writes return gaps may not give a mirror a positive one (the beam
  would carry on through the back of it). Mixing the two spellings is an error
  rather than a guess.

**First order on a return leg.** The paraxial state is carried in the frame of
the *light*, so a transfer is the gap's magnitude and a surface met from behind
has the negative of its power — the same sag bends the other way when the beam
comes from the far side. Radius signs therefore follow the file's own axis on
both legs, and a lens + mirror + the same lens traces exactly like the unfolded
two-lens system.

**Real rays on a return leg.** `taffeta_core` orients a hit's normal against the
incoming ray, and `taffeta_core::snell` orients it again, so the intersection is
found along the reversed direction and the refraction is evaluated with the media
in stack order — the order the light meets them, air → glass out and glass → air
back. A reference plane (`SurfaceRole::Dummy`, what a break that carries a
thickness of its own becomes) is the one row that cannot block a ray.

**The evidence.** `system::tests::a_negative_gap_places_the_vertex_along_the_local_axis`
puts the hand-written 45°/45°/−20 mm stack at `(0, 20, 40)`, the position the
file's own walk gives. `paraxial::tests::a_double_pass_equals_the_unfolded_twin`
traces the double pass and its unfolded twin to 1e-12 relative in EFL, BFL, every
surface height and slope, both pupils and the chief ray of a 2° field, and pins
the double pass against the hand y–nu trace
(`EFL = 26.3004091174752 mm`, `BFL = 22.8521332554062 mm`).
`paraxial::tests::a_spherical_mirror_reports_minus_half_its_radius` states the
mirror convention it reports: a radius is measured in the surface's own frame,
whose `+z` is the side the light arrives from, so a concave mirror facing the beam
has `R < 0` and `f = −R/2` (`φ = −2·n·c`).
`trace::tests::a_plane_mirror_folds_a_converging_beam_to_the_mirrored_focus`
sends a 50 mm lens's bundle into a 45° mirror whose plane is `z = y + 30` and
finds every ray through `(0, 20, 30)`, the mirror image of the `(0, 0, 50)` focus.
`trace::tests::a_return_leg_refracts_with_the_media_in_stack_order` checks a
double pass through a plate: 30° in air, 19.47° in the glass, 30° back out with
the normal component reversed, `n_before`/`n_after` of `(1, 1.5)` then
`(1.5, 1)`, and the optical path `1.5·glass + air`.
`trace::tests::a_double_pass_spot_equals_the_unfolded_twins` traces four rays —
heights of the pupil and two fields — through the double pass and through the
two-lens system and finds the same image-plane hit to 1e-9 mm, with a
non-vacuity check that the spot is off the vertex.

**The two fixtures.** Their vertices are compared against a walk of the file's
own table written out in `tests/import.rs` — breaks compose on the carried frame,
`DISZ` runs signed along the frame it leaves — that shares no code with the
conversion; both agree to 1e-12.

| Fixture | Rows | Image vertex (mm) | Spot at the image, local |
|---|---|---|---|
| `one_mirror_up_45deg.zmx` | 5, stop 1 | `(0, 20, 40)` | `(x, y)` unchanged |
| `simple_fold_mirror_up.zmx` | 7, stop 1 | `(0, 50, 90)` | `(x, y)` unchanged |

Both are flat-mirror relays, so they are afocal: there is no EFL to pin, and what
is pinned is the image position and the spot. The spot is a hand result — a 45°
fold about `x` leaves `x` alone and the second turn composes the `y` translations,
so a ray launched at `(x, y)` lands at `(x, y)` in the image plane's own frame,
which the test checks for three launch points. `simple_fold_mirror_up.zmx`'s
vertices are also the ones a reader gets by hand: 40 mm to the first mirror, 50 mm
up the folded beam to the second at `(0, 50, 40)`, its own −45° break returning
the beam to `+z`, and 50 mm of return leg landing at `(0, 50, 90)`.

## 11. Diffraction gratings (`DGRATING`)

The last fixture the reader refused. `flat_transmission_grating.zmx` is a 5 mm
N-BK7 plate with a `DGRATING` surface on its back face, 30 mm in front of the
image plane, and it now imports and traces.

**How the parameters are read.** Zemax writes the grating's two `PARM` records as

- `PARM 1`: the grating frequency in **lines per micrometre**. The fixture writes
  `0.2`, which is one line every `1/0.2 = 5 µm`, and 0.2 lines/mm would be a 5 mm
  period whose first order at 587 nm is 0.0067° — a thousandth of the 6.7° the
  file's rays actually take. A density is per micrometre and not per file unit, so
  `UNIT` does not scale it and no other unit reading is consistent with the file.
- `PARM 2`: the diffraction order the design uses. The fixture writes `−1`, and
  order −1 at 5 µm gives `sin θ = −0.1174` in air, which is the direction
  Optiland's test of the same design records — an independent confirmation of the
  reading, and of the `y` axis the grating disperses along.

The reader keeps both on `FormatSurface::diffraction_grating`
(`FormatDiffractionGrating { lines_per_um, order }`, with `period_mm()` as the
inverse) and leaves `parameters` empty, exactly as it does for a coordinate
break. A missing density or order, a density that is not positive, a fractional
order and any third parameter are `UnsupportedParameter` errors: half a grating
is not a plane.

**How it maps.** `Row::grating(Grating::new(period_mm, order))` and
`SystemBuilder::build` gives the row `taffeta_core`'s
`Diffractive::ideal(LinearGrating, Side::Transmit, order)`. There is no second
grating equation in the workspace: the phase, `snell::diffract` and the branch
kinds are all core's. `Grating::new` puts the grating vector along local `+y`
(Zemax's grooves run along `x`), a `mirror()` row reflects its order instead of
transmitting it, and the row's radius and conic remain the substrate. The import
reports the one thing the file cannot say: the grating is ideal, so all its power
goes into that order and the orders either side are not emitted.

**The order that cannot propagate.** In the sequential trace a diffractive surface
that emits nothing is `BlockReason::Evanescent { surface }`, the ray keeps the
part of the path that exists, and `trace_through` turns that into an error naming
the surface and the reason. `tests/grating.rs` pins it with a 0.5 µm period at
587 nm from air, where `n sin θ = 1.174` fits neither the medium the light comes
from nor the one it would leave into.

**Tests.** `crates/taffeta/tests/grating.rs` (4): the fixture's rows, roles and
findings; the grating equation at 486.1327, 587 and 656.2725 nm for all three
fields to 1e-12; the axial and 10° image positions against hand-derived values
`30 · tan(asin(sin θ_field + m λ / d))` — computed in the test, never read from
the tracer — and the evanescent order. `builder::tests` adds 4 at the row level
(transmitted order, reflected order, evanescent report, refused rows).
`crates/taffeta-io` adds the reading (`tests/optiland.rs`) and the three refusal
paths (`tests/errors.rs`), and its fixture README no longer calls the file
refused.
