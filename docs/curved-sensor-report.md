# Sensor films at many angles, and curved sensors

Branch `opticsWolf/w5-sensor`. The first round started from `dev` at `2b957735`:

1. a film table that serves a sensor from both sides (section 1);
2. curved detectors for `SensorMap`, with an eye as the example (sections 2 to 6).

The second round started from `dev` at `4091d09a`:

3. rays on the edge of the stop are no longer lost (section 7);
4. spot, MTF and irradiance along a curved image in `taffeta-seq` (section 8);
5. two more bench variants (section 10).

No run times were measured. The commands to run later are in section 10.

## 1. The film table

### What was missing

A sensor with a film solves the film once for every new angle. A film table avoids
that, and `SensorResponse` already accepted any `Coating`. But `CoatingLut` does not
fit a sensor:

- Its back side is light from the *back medium* into the front one. A sensor hit from
  behind is light from the *scene* medium again, through the reversed film. The table
  refuses it.
- It always tabulates both sides, so it cannot be built on an absorbing sensor medium.

### What was built

- `EntranceLut` (`taffeta-coatings/src/entrance.rs`): two tables, both from the scene
  medium into the sensor medium, one for the film and one for the reversed film.
- `CoatingLutBuilder::front_only()`: a table without a back side. A query from the back
  is then outside the table and gives an error.
- Python: `SensorResponse.tabulated(stack, registry, outside, medium,
  wavelength_range_nm, angle_intervals=128)`.
- The `SensorResponse` documentation recommends `EntranceLut` with 128 angle intervals
  and a 2 nm wavelength step.

### Error against the solved film

`tests/sensor_film_table.rs`: 400 polarized rays in a 30° cone, at 451.3, 512.7, 586.9
and 643.1 nm, from both sides. Three cases: a dielectric film on a clear medium, the
same on an absorbing medium, and an absorbing film. Worst case, relative to the
incident power:

| Angle intervals, wavelength step | Signal | Stokes | Ledger | Field of one hit | Film solves to build both tables |
|---|---|---|---|---|---|
| 32, 8 nm | 3.3e-4 | 6.7e-4 | 5.6e-4 | 1.3e-3 | 6,656 |
| 64, 4 nm | 6.1e-5 | 1.2e-4 | 9.7e-5 | 2.4e-4 | 19,648 |
| 128, 2 nm | 2.1e-5 | 4.1e-5 | 3.4e-5 | 7.9e-5 | 67,406 |

An 80° cone with the finest table gives 1.6e-5, 3.5e-5, 2.2e-5 and 9.9e-5. The single-hit
error includes the phase between s and p.

- The solved film is solved once per new angle: 400 times for 400 rays, for each side
  and wavelength. The table solves nothing while it is read.
- A medium, wavelength or angle outside the table is an error, never a silent guess.

The table's own `max_power_error` stays near 1e-2 for the clear medium at every
resolution. It comes from the last cells before grazing incidence. The maps above do
not see it. See section 9.

## 2. Curved detectors: what was built

`SensorMap` now works on a curved detector. Nothing has to be switched on.

- **Shapes.** Conic, asphere, biconic, toroid, polynomial freeform, Zernike and Forbes
  surfaces, concave or convex, lit from either side.
- **Refused.** The axicon, the Powell roof and the Fresnel lens have points, ridges or
  steps without a normal. Shapes from outside `taffeta-core` are refused because their
  smoothness is not known.
- **Local plane.** The incidence angle, s and p, the projection, the film, the obliquity
  and the analyzer all use the normal at the hit.
- **Map coordinates** (`SensorCoordinates`):
  - `Projected`: the detector's `(x, y)`, the default and the old behaviour;
  - `ArcLength`: the radius is the arc length from the vertex;
  - `FieldAngle { from_z_mm }`: the radius is the angle in degrees seen from a point on
    the axis, such as the nodal point of an eye.

  The last two need a surface of revolution.
- **Areas.** `SensorMap::cell_areas_mm2` and `irradiance_map`, and the free function
  `sensor_cell_areas_mm2` for any other cell map. Cells hold power, as before.
- **Python.** `Detector.with_curvature(radius_mm, conic_constant)`, `SensorCoordinates`,
  the `coordinates` argument and the two methods of `SensorMap`, and
  `sensor_cell_areas_mm2`.

## 3. Model and assumptions

- **A surface is a sheet** `z = sag(x, y)`. A sphere is at most a hemisphere. A retina
  that reaches past its equator is not covered.
- **Local axes.** The detector's x and y are turned by the shortest rotation that takes
  the detector's axis to the local normal. On a flat detector they are the old axes. On
  a surface of revolution this equals carrying them along the meridian without twist.
- **Far from the vertex** no choice of axes is free of twist in every direction. Going
  once around the vertex at slope β, the axes turn by `2π(1 − cos β)` against the
  surface: 0.8 % of a turn at 7°, 13 % at 30° and a full turn at 90°. Neighbouring
  analyzers far out are therefore turned a little against each other.
- **Areas.** On a surface of revolution the area of a cell is a line integral along its
  border, cut at the rim. On a freeform it is an adaptive integral over the cell.
- **One hit is local.** Light that a real bowl scatters from one side to the other is
  not followed.

### Interference stays flat

`CoherenceDetector` refuses a curved detector in every mode, with a clear error.
`BeamTracer` refuses curved surfaces already. A correct version needs:

1. the outline of the polygon beam on the surface, which is a curve and not a polygon;
2. the optical path at every point, which follows the sag. Over one cell on a steep part
   it can change by many wavelengths, so the average over a cell needs the local path
   gradient of each pair of beams;
3. the local axes and incidence angle at every cell instead of one for each beam;
4. true cell areas for the power.

## 4. The eyebox

The Stokes map of `Eyebox` was wrong on a curved detector. A hit stores its Stokes
vector for the local normal, but the map turned it as if it belonged to the normal at
the vertex. It now reads the field of the hit directly. Flat detectors take the old
path. The test compares it with an independent rotation, to 1e-12.

The scalar maps were right as power per cell. Their irradiance and uniformity are per
*projected* area. The documentation now says so and names `sensor_cell_areas_mm2`.

## 5. How it was checked

`crates/taffeta-waveguide/tests/curved_sensor.rs`, 15 tests:

| Check | Result |
|---|---|
| Cells of a sphere against their closed form | 1e-11 |
| Whole hemisphere, in all three coordinates | 1e-12 |
| Half ellipsoids, k from −0.6 to 3 | 1e-11 |
| Border integral against integral over the cell | 1e-11 |
| Point source at the centre of a sphere: normal incidence (a steep obliquity power loses nothing) | 1e-11 |
| The same: irradiance `I/R²` | mean within 0.05 %, worst cell 2.6 % with 60,000 rays |
| Wall of an integrating sphere: `Φ/(4πR²)` | mean within 0.01 %, worst cell 1.9 % |
| Collimated beam on a sphere: projection and cosine of the incidence angle, concave and convex, both sides | 1e-12 |
| Large radius against the flat sensor, with film, obliquity and analyzers | 1.95e-4 at 10 m, 1.95e-6 at 1 km |
| Scene and detector turned together | below 1e-11 |
| Stokes vector on six conics against a separate vector calculation | 9e-13 |
| Power ledger closes | 1e-12 |

The worst-cell numbers are the unevenness of the ray pattern, not of the areas.

The tests found one defect in the new code: on an asphere with a rim the total area came
out as not a number. It is fixed.

**A second defect was found in the second round, after the merge.** When a cell border
only touches the rim of a hemisphere, the cells there got the area zero. Example: a
sphere of 12 mm on a grid with a line at y = 12 mm lost 19.6 of 904.8 mm². It is fixed in
its own commit. A new test covers six such grids to 1e-11. Of the areas compared, only
those of cells cut by a hemisphere's rim changed otherwise, in the last digits.

**Flat detectors are bit-identical.** A program ran the old commit `d5bf8d38` and the
new code on the same input: 4000 polarized rays from both sides onto a plain and a
tilted detector, with film, obliquity and analyzer mosaic, for `SensorMap` and `Eyebox`
with both splats, and `CoherenceDetector` in three modes with and without a sensor. All
20 digests of the result bits are equal. The program was not committed.

## 6. The eye

```
cargo run --release -p taffeta --example schematic_eye
```

### Sources

- The relaxed Navarro eye at 589.3 nm: Kaschke, Donnerhacke, Rill, *Optical Devices in
  Ophthalmology and Optometry*, Table 2.3, in the
  [publisher's sample chapter](https://application.wiley-vch.de/books/sample/3527410686_c02.pdf).
- The spherical retina of 12 mm and the iris at the lens vertex:
  [Liu and Thibos 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5404965/), who use the
  model of Navarro 1985 and Escudero-Sanz and Navarro 1999.
- The two original papers were not available to read. These are second-hand data.

**A misprint in the source.** Table 2.3 gives 1.3670 for the cornea. So does a second
book, Table 36-16 of the
[*Handbook of Optical Systems* chapter](https://application.wiley-vch.de/books/sample/3527403809_c01.pdf).
With 1.367 the power comes out as 60.596 D. The same table says 60.416 D. With 1.376 all
published numbers come out. The example uses 1.376, and a test checks both.

### Against published numbers

| Quantity | Computed | Published |
|---|---|---|
| Power, D | 60.416 | 60.416 |
| Focal points F, F′, mm | −14.969, 24.004 | −14.969, 24.004 |
| Principal points P, P′, mm | 1.583, 1.890 | 1.583, 1.890 |
| Nodal points N, N′, mm | 7.145, 7.452 | 7.145, 7.452 |
| Pupils E, E′, mm | 3.042, 3.682 | 3.042, 3.682 |

These are first-order numbers. No published spot or MTF value could be read as a
number, so the off-axis results below are checked against theory and the second engine
only.

### Flat against curved retina

RMS spot radius for a 3 mm iris, measured in space, in µm:

| Field | Flat | Curved | Incidence angle flat / curved |
|---|---|---|---|
| 0° | 5.4 | 5.4 | 0° / 0° |
| 10° | 23.6 | 7.0 | 8.1° / 5.6° |
| 20° | 80.1 | 13.9 | 16.2° / 11.2° |
| 30° | 183.2 | 26.2 | 24.2° / 16.6° |
| 40° | 348.4 | 42.8 | 32.1° / 21.8° |

A separate meridional ray trace gives 5.38 µm on axis. Seen from the nodal point, the
image lies within 0.2° of the object angle out to 40°.

Irradiance under an evenly bright unpolarized sky, per true area, centre = 1:

| Seen from N′ | 0–10° | 10–20° | 20–30° | 30–40° |
|---|---|---|---|---|
| Flat | 1.000 | 0.903 | 0.727 | 0.508 |
| Curved | 1.000 | 0.993 | 0.968 | 0.944 |

### What a better eye model still needs

Not built here:

- a gradient-index lens instead of one index of 1.42;
- the Stiles-Crawford weighting, which depends on where a ray crosses the pupil;
- the dispersion of the four media; the source gives the Herzberger data;
- a cone density that depends on the field;
- a decentred pupil, and the fovea about 5° off the axis;
- a retina past its equator.

## 7. Rays on the edge of the stop

### Cause

The suspicion was right, with one addition. `Aperture::contains` compares exactly, and an
aimed ray does not land exactly.

| Aiming | How far outside a lost edge ray lands | Lost |
|---|---|---|
| Real, eye, 24 rings (144 edge rays) | 1.8e-15 to 9.8e-10 mm, always below the tolerance of 1e-9 | 144, 68, 11, 15, 41 at 0°, 10°, 20°, 30°, 40° |
| Real, singlet with the stop on a rear surface (72 edge rays) | below the tolerance | up to all 72 |
| **Paraxial, the default**, stop in front | up to 8.9e-16 mm: round-off | 8 to 15 of 72 |

No ray inside the edge was lost. A paraxial launch at a stop behind a lens can miss by
aberration, 4.6e-4 mm and more in the singlet. Those rays are rightly blocked, and stay so.

### Fix

The apertures and all tracers are unchanged. The *requested point* moves instead.

- **Real aiming:** a point on the edge is aimed 0.5e-9 mm inside it, and solved to
  0.4e-9 mm. The ray passes, and is still within 1e-9 mm of the point asked for.
- **Paraxial launch:** a point on the edge moves inside by round-off, 16 units in the last
  place of the largest length involved.
- A point further from the edge than this slack keeps its bits.
- All aperture shapes are covered, also decentred ones, the inner edge of a ring and the
  edge of an obscuration.

The scalar, polarized, differential, packet and ghost traces all start from the
launcher's ray, so they cannot disagree.

The logic is in the new `crates/taffeta-seq/src/stop_edge.rs`. `aiming.rs` calls it. The
changes there stay clear of `launch_geometry` (lines 357 to 383) and of the lines around
it.

### Check

`crates/taffeta-seq/tests/stop_edge.rs`, 5 tests. Four of them, and the eye test below, fail
without the fix. The fifth checks the rays that must stay blocked.

- Three stop positions, both aiming modes, near and far object, five radii, three fields:
  no edge ray is lost, and every ray is within 1e-9 mm of its point. The scalar,
  polarized and differential traces and both bundle paths block the same rays.
- A ray aimed 1e-8 mm outside is still blocked. So is a paraxial launch that aberration
  carries outside.
- A ghost has the same power as with a stop that is 1 % too wide for the same rays.
- The eye, 24 rings on axis: no ray blocked, RMS spot 5.803 µm. The separate meridional
  trace gives 5.8031 µm. Before the fix it was 5.10 µm.

### Pinned numbers

No pinned number moved. No expected value or tolerance in an existing test was changed, and
the whole suite passes with the fix, the comparisons with recorded Optiland values
included. The pinned ghost closed forms, good to 1e-12, pass too: the paraxial shift is
smaller than that. Values computed with edge rays do change where rays were lost, as in
the eye.

### Ghosts

`analysis/ghost.rs` was only read. It needs no change: it takes its rays from the
launcher. It always sets the pupil radius itself, so the fix also holds for a launcher
with `with_pupil_radius`. A ghost that meets the stop a second time is not aimed there,
and gets no slack.

## 8. Values along a curved image

### What the default values mean

They keep their bits. The documentation now names what they are.

- **Spot and ray fan:** the hits projected along the image's axis on the plane of its vertex.
- **Geometric MTF:** cycles per mm of that projection. Along a surface that slopes by β the
  same modulation has `cos β` times the frequency.
- **Diffraction MTF, PSF and every cutoff:** a flat image parallel to the vertex plane.
- **Irradiance:** per mm² of the projection.

**On a steep image the geometric curve and its own cutoff therefore do not share a
scale.** At 40° in the eye the default cutoff is 288.9 cycles/mm. The cutoff along the
retina, 316.5 cycles/mm, would be 538.6 on the scale of the projected hits. My first report
gave only the factor `cos β`. That is right for the geometric curve, not for the cutoff.

### What was added, all opt-in

| Rust | Python | Gives |
|---|---|---|
| `SurfaceSpot` | `SurfaceSpot` | RMS and largest radius in space; the spot in the tangent plane as a normal `SpotDiagram` |
| `TangentPlane` | inside `SurfaceSpot` | contact point, axes and slope |
| `Mtf::geometric_on_surface`, `geometric_sampled_on_surface`, `diffraction_on_surface` | the same names | frequencies and cutoff along the surface |
| `PupilFunction::compute_on_surface` | the same name | the PSF's pixels along the surface |
| `IrradianceAnalysis::per_true_area`, `surface_cell_areas_mm2` | `ResolvedSystem.surface_cell_areas_mm2` | irradiance per true area; true cell areas |
| exists | `Row.image()` | a curved image in Python; without it the rest could not be reached |

- The plane touches the image at the chief ray's hit. If the chief ray is blocked, it is
  the point above the mean of the marginal rays.
- Its axes follow the same rule as those of `SensorMap`. `y` is the meridian for a field
  in `y`.
- The diffraction limit uses the marginal rays in this plane. If one of them is blocked,
  the paraxial slope is used, as by default, but foreshortened by the chief ray's tilt.
  In a test at 10° it is 3.4 % below the real rays, because it leaves out the greater power
  of a lens for oblique light.
- An axicon, a roof and a Fresnel surface are refused, as in section 2.
- `per_true_area` returns an array and not an `IrradianceMap`, because the map's own cell
  area would then give a wrong power.
- `IrradianceAnalysis` has no Python binding, so only the areas are bound.

The area code moved to `taffeta_core::surface_map`. The public paths of the waveguide
crate still work: `SensorCoordinates`, `sensor_cell_areas_mm2` and the module
`sensor_surface`.

### Check

The eye, against the separate meridional trace, extended to a field angle and to the
spherical retina. Upper marginal ray, distance from the chief ray in µm:

| Field | Slope | Projected | Tangent plane | In space | Cutoff, default / along the retina, cycles/mm |
|---|---|---|---|---|---|
| 20° | 27.45° | 49.03 | 55.19 | 55.19 | 335.0 / 342.1 |
| 40° | 54.01° | 68.15 | 115.22 | 115.22 | 288.9 / 316.5 |

- Four rays for each field agree with it to 2e-6 µm, the slope to 1e-6°, the bandwidths to
  2e-9.
- Geometric MTF: at 40° and 20° the curve along the retina at `f·cos β` equals the default
  one at `f` to 5e-3. The two bin the spot differently.
- A flat image, plain and tilted, gives the same values both ways to 1e-8 or better.
- Irradiance on a sphere keeps its power to 1e-13, and follows the slope of each cell.

**Defaults are bit-identical.** A program that was not committed ran before and after this
part:
flat and curved retina, both aiming modes, three fields, spots with three patterns, all
MTFs, the PSF, two irradiance estimators and the cell areas. All 198 digests were equal
before the fix of the rim in section 5, which changes one of them, a set of cell areas.

## 9. Found elsewhere, not changed

1. **Wavefronts** (`opd.rs`) use the true hit points and are right on a curved image.
   **Seidel sums** describe the optics alone and do not include the image curvature.
2. **`CoatingLut` near grazing.** `max_power_error` hardly falls with a finer table on a
   high-index medium (1.2e-2 to 1.1e-2). The likely cause is the interpolation in the
   last cells before 90°. It was not studied further.

## 10. To run later

On a quiet machine:

```
python scripts/f7-bench.py sensor
```

The group now also measures, in `crates/taffeta-waveguide/tests/f7_deposit.rs`:

- `sensor_film_table_and_mosaic`: the mosaic sensor with `EntranceLut` (128 intervals,
  2 nm), on the same rays as the solved film;
- `entrance_lut_build`: building that table, on its own;
- `sensor_flat`, `sensor_sphere_projected`, `sensor_sphere_arc_length`: the bare sensor on
  a plane and on a sphere of 20 mm, with the same rays in a 30° cone. The meridian for the
  arc length is tabulated before the timing starts.

The benches were compiled and not run. Their comparisons, without the timings, were run
once with an empty timing function, and hold.

### Final checks of the second round

`cargo fmt`, clippy and `cargo doc` with warnings as errors, and `mypy --strict` are clean.
1627 Rust tests passed, 100 are ignored (benches and measurements). 306 Python tests passed;
`test_overhead.py` was left out as told.

## 11. Files outside this task's own area

First round:

- `crates/taffeta-coatings/src/entrance.rs` (new), `lut.rs` (`front_only`, `sides`),
  `lib.rs` (one export line);
- `crates/taffeta/examples/schematic_eye.rs` and `crates/taffeta/tests/schematic_eye.rs`
  (new);
- `crates/taffeta-py/src/waveguide.rs` (`Detector.with_curvature`), `__init__.py`,
  `_taffeta.pyi`.

Second round, besides the four analysis files named in the task:

- `crates/taffeta-seq/src/aiming.rs`, `lib.rs` (one line), `stop_edge.rs` (new);
- `crates/taffeta-seq/src/analysis/tangent.rs` (new), `mod.rs` (exports);
- `crates/taffeta-core/src/surface_map.rs` (moved from the waveguide crate), `lib.rs` (one
  line);
- `crates/taffeta-py/src/sequential.rs`, `analysis.rs`, `__init__.py`, `_taffeta.pyi`.

`crates/taffeta/src/lib.rs` was not touched.

## 12. Proposed amendments

The proposals of the first round are in the shared documents since `4091d09a`. New ones:

**`docs/results.md`**, a short new entry:

> **Curved images in the sequential engine.** `SurfaceSpot`, the `on_surface` variants of
> the MTF and `per_true_area` measure along the surface; the defaults stay projected. In
> the Navarro eye at 40° they agree with a separate meridional trace to 2e-6 µm
> ([report](curved-sensor-report.md), section 8). Rays aimed at the edge of the stop now
> pass it in every tracer (section 7).

**`docs/followup-plan-0.2.x.md`**, in "Films at many angles":

> The bench variants for `EntranceLut` and for a curved `SensorMap` exist in the group
> `sensor`; they have not been run.

**`crates/taffeta-py/CHANGELOG.md`**:

> - **Rays on the edge of the stop are no longer lost to round-off.** Spots, MTFs and maps
>   with rays on the edge, such as `PupilPattern.hexapolar`, may change where rays were lost.
> - **`SurfaceSpot`** measures a spot along a curved image. **`Mtf.geometric_on_surface`**,
>   **`Mtf.geometric_sampled_on_surface`**, **`Mtf.diffraction_on_surface`** and
>   **`PupilFunction.compute_on_surface`** count frequencies along it.
>   **`ResolvedSystem.surface_cell_areas_mm2`** gives true cell areas. The defaults stay
>   projected.
> - **`Row.image()`** makes a row the image, which may be curved.
> - Fixed: `sensor_cell_areas_mm2` lost the cells whose border just touches the rim of a
>   hemisphere.
