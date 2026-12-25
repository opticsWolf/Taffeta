# Sensor films at many angles, and curved sensors

Branch `opticsWolf/w5-sensor`, from `dev` at `2b957735`. Two parts:

1. a film table that serves a sensor from both sides (section 1);
2. curved detectors for `SensorMap`, with an eye as the example (sections 2 to 6).

No run times were measured. The commands to run later are in section 8.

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
not see it. See section 7.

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

`crates/taffeta-waveguide/tests/curved_sensor.rs`, 14 tests:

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

## 7. Found elsewhere, not changed

1. **Rays on the edge of the stop are lost** (`taffeta-seq`, real ray aiming). In the eye
   the stop has a fixed radius of 1.5 mm. The hexapolar pattern with 24 rings has 144
   rays on the edge. On axis all 144 are blocked, probably because the solved ray lands
   outside by round-off or by the aiming tolerance. The RMS spot is 5.10 µm. A separate
   calculation of the same pattern gives 5.80 µm. A pattern without edge rays gives
   5.452 µm, and the separate calculation 5.455 µm. `SpotDiagram::blocked()` shows the
   loss, but nothing warns. The place to fix it is `aiming.rs` or the aperture test in the
   sequential trace.
2. **Spots on a curved image** (`spot.rs`) are projected on the plane of the vertex. The
   projection is not named in the documentation. In the eye at 40° the diagram gives
   37.2 µm and the spot in space is 42.8 µm.
3. **MTF on a curved image** (`mtf.rs`, `image_bandwidth` in `psf.rs`). Frequencies are
   per mm of the projected `(x, y)`, and the diffraction limit uses the normal at the
   vertex. In the direction of the slope, the frequency along the surface is the stated
   one times the cosine of the slope. At 40° in the eye the slope is about 54° and the
   factor about 0.59. This follows from reading the code; no MTF was computed.
4. **Irradiance in `taffeta-seq`** is per projected area on a curved image.
5. **Wavefronts** (`opd.rs`) use the true hit points and are right on a curved image.
   **Seidel sums** describe the optics alone and do not include the image curvature.
6. **`CoatingLut` near grazing.** `max_power_error` hardly falls with a finer table on a
   high-index medium (1.2e-2 to 1.1e-2). The likely cause is the interpolation in the
   last cells before 90°. It was not studied further.

## 8. To run later

The film table against the solved film, and curved against flat, need a quiet machine.
The existing group measures the solved film:

```
python scripts/f7-bench.py sensor
```

It does not yet have a variant with `EntranceLut` or with a curved detector. Two variants
should be added to its bench in `crates/taffeta-waveguide/tests/f7_deposit.rs`: the
mosaic sensor with `EntranceLut` (128 intervals, 2 nm) on the same cone, and the bare
sensor on a sphere in `Projected` and `ArcLength` coordinates. The time to build the
table has to be measured separately from the time to read it.

## 9. Files outside this task's own area

- `crates/taffeta-coatings/src/entrance.rs` (new), `lut.rs` (`front_only`, `sides`),
  `lib.rs` (one export line);
- `crates/taffeta/examples/schematic_eye.rs` and `crates/taffeta/tests/schematic_eye.rs`
  (new);
- `crates/taffeta-py/src/waveguide.rs` (`Detector.with_curvature`), `__init__.py`,
  `_taffeta.pyi`.

`aiming.rs` and `crates/taffeta/src/lib.rs` were not touched.

## 10. Proposed amendments

**`docs/results.md`, §5.30**, replace "Limits: polarized point hits on a plain, planar
absorbing detector with one fixed normal; curved sensors are outside this
implementation." with:

> Limits: polarized point hits on a plain absorbing detector. Since
> [curved sensors](curved-sensor-report.md) it may be any smooth built-in shape, read in
> the tangent plane at each hit, with true cell areas. Coherent sums still need a flat
> detector.

and add after the sentence on 497 ms with a film:

> `EntranceLut` replaces the solve with a table. At 128 angle intervals and 2 nm the maps
> differ by at most 4.1e-5 of the incident power. Its run time is not measured yet.

**`docs/results.md`, table row on projecting sensors**: change "plain, planar absorbing
detector with one fixed normal" to "plain absorbing detector, flat or curved".

**`docs/followup-plan-0.2.x.md`**, new items:

> - Rays on the edge of a fixed stop are blocked under real aiming; the hexapolar spot
>   loses its outer ring (curved-sensor report, section 7).
> - Name the projection in `SpotDiagram`, `mtf` and `irradiance` on a curved image, or add
>   values along the surface.
> - Bench `EntranceLut` and the curved `SensorMap`.

**`crates/taffeta-py/CHANGELOG.md`**, under Detectors:

> - `SensorResponse.tabulated` reads a sensor film from a table, for light from both sides.
> - `Detector.with_curvature` makes a spherical or conic detector. `SensorMap` reads it in
>   the local plane, takes `coordinates=SensorCoordinates…`, and has `cell_areas_mm2` and
>   `irradiance_map`. `sensor_cell_areas_mm2` serves other maps.
> - `CoherenceDetector` refuses a curved detector.
> - Fixed: the Stokes map of an `Eyebox` on a curved detector.
