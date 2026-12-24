# D1 projecting sensor response

Baseline: `14c503c2`. Scope: `taffeta-waveguide` only. The eyebox, the beam
Stokes deposit and `beam/coherence.rs` are unchanged. The shared plan and
results files were not edited; proposed amendments are in section 5.

## 1. What was built

A new module, `crates/taffeta-waveguide/src/sensor.rs`, re-exported from the
crate root. Nothing in it runs unless a caller builds a `SensorMap`.

| Type | Role |
|---|---|
| `ProjectingSensor` | The model: projection, plus an optional response, obliquity and analyzer |
| `SensorResponse` | An existing `Coating` on a sensor `Material` |
| `Obliquity` | `Uniform` (default), `Cosine`, or `CosinePower(n)` |
| `Analyzer` | A passive Jones operator fixed in detector `(x, y)`: linear, circular, or custom |
| `SensorMap` | The cell grid: signal, Stokes vector in front of the analyzer, and a power ledger |
| `recover_linear_stokes`, `recover_stokes` | Stokes parameters from the 4 linear, or 6 linear and circular, readings |

`with_analyzer` puts one analyzer over every cell. `with_analyzer_mosaic`
repeats a tile, as a polarimetric camera does. `SensorMap::channel` reads the
same cells through any other analyzer, for a pixel that measures several at one
place.

## 2. The model

For a hit of incident field `E = E_s ŝ + E_p p̂`, with `|E|²` its power:

1. **Response.** The coating admits `T_s` and `T_p`, with the phases of its
   transmission amplitudes. The incident medium is the scene's.
2. **Projection.** Only the in-plane field is kept. The bare sensor reads
   `|E_s|² + cos²θ |E_p|²`; the axial `sin²θ |E_p|²` is booked as projected away.
3. **Obliquity.** A power factor in the incidence angle.
4. **Analyzer.** The Jones operator on `(E_x, E_y)`.

Three choices need to be known when reading results:

- **With a response, the projected field is the refracted one.** The factor on
  p is then `T_p cos²θ₂`, not `T_p cos²θ`. The plane sits inside the sensor, and
  in silicon the light there is close to normal. An uncoated response with equal
  media gives exactly the bare projection.
- **The geometric cosine is already in the map.** Hits carry power, and an
  oblique beam covers a larger footprint. `Obliquity::Cosine` is an additional
  pixel acceptance, so it is not the default.
- **Axes are fixed in the detector.** For arrival along local `−z` the eyebox
  reads in `(x, −y)`, so its `S₂` and `S₃` have the opposite sign to the
  sensor's. For arrival along `+z` the two agree.

The ledger closes as `incident = response loss + projected away + obliquity loss
+ analyzer loss + outside + recorded`.

**D2 isolation.** `SensorMap` adds powers only, so no two hits interfere. The
D2 isolation keys and `CoherenceDetector` are untouched.

## 3. Checks

```sh
cargo test -p taffeta-waveguide --test sensor
```

All 11 tests pass. Expected values are written out in the test file from the
geometry and the textbook equations. The tolerances are absolute.

| Acceptance item | Test | Tolerance |
|---|---|---|
| Parity at normal incidence, cell by cell against `Eyebox::stokes_map`: 4 states, tilted detector, both `SubBin` modes | `normal_incidence_equals_the_rotation_eyebox` | 1e-13 |
| Oblique closed form for Stokes vector, signal and ledger: 5° to 80°, 4 azimuths, 3 obliquity settings | `oblique_projection_and_obliquity_match_the_closed_form` | 1e-13 |
| Malus's law with a plane-fixed analyzer at 50° | `a_plane_fixed_analyzer_follows_malus_at_oblique_incidence` | 1e-13 |
| Known partially polarized Stokes input recovered from 6-channel, 4-channel and co-located pixels, and the in-plane state at 40° | `a_polarimetric_pixel_recovers_a_known_stokes_input` | 1e-13 |
| Bare interface against Fresnel (n = 1.5 and 4) and Brewster's angle | `a_bare_sensor_interface_matches_textbook_fresnel` | 1e-12 |
| `NavetteCoating` film on n = 4 against the Airy formula, to 70° | `a_thin_film_sensor_matches_the_airy_formula` | 1e-9 |
| Index-matched interface equals the bare projection, from both sides | `an_index_matched_interface_is_the_bare_projection` | 1e-12 |
| Hits of opposite phase add as powers; orthogonal states add to unpolarized | `hits_add_as_powers_whatever_their_phase` | 1e-13 |

The other three cover arrival from behind, a coating with powers only or one
that refuses, and invalid input with hits off the map.

Regression checks, debug build:

- `cargo test -p taffeta-waveguide`: 352 passed, 0 failed, 52 ignored. The
  ignored tests were not run. This includes the 7 D2 coherence tests. One
  input check in `sensor.rs` was then rewritten for clippy without changing its
  meaning, and the `sensor` and `coherence` tests were run again and pass.
- `cargo clippy -p taffeta-waveguide --all-targets -- -D warnings`,
  `cargo doc -p taffeta-waveguide --no-deps` with `-D warnings`, and
  `cargo fmt --all --check` are clean.
- Other workspace crates were not tested; the change only adds public items to
  this one.

Review coverage includes oversized grids, non-finite analyzer angles and
operators with entries large enough to overflow a power calculation. All 11
sensor tests and 7 D2 coherence regressions passed after these checks were added.

## 4. Limitations

> **2026-12-24:** points 1 and 2 are replaced by the
> [coherent detector report](coherent-detector-report.md).
> Point 8 now has a test, see the [small-items report](followup-small-items-report.md), item b.

1. **Ray hits only.** `SensorMap` takes polarized `TraceResult`s. Polygon beams
   are not supported.
2. **No coherent sensor.** Fields of overlapping beams are not projected before
   they interfere. At steep crossing angles this changes the fringe contrast of
   p-polarized light. `ProjectingSensor::expose` returns the plane field that
   `CoherenceDetector` would need.
3. **Flat sensor.** The detector frame's axis is used as the normal everywhere.
4. **The detector surface must be a plain planar absorber.** Its interface
   response is evaluated by the sensor model.
5. **The wavelength is a caller argument.** A hit does not carry it. It matters
   only with a response.
6. **Mosaic recovery assumes the tile is evenly lit**, with one Stokes vector
   across its cells. There is no demosaicing.
7. **Recovered Stokes vectors describe the in-plane field.** At oblique
   incidence that is not the arriving wave; the response is not inverted.
8. **Absorbing sensor media** use the normalized complex refracted p axis. No
   test covers that case.
9. **Not modelled:** microlenses, crosstalk, quantum efficiency and noise.
10. **No Python binding** and no throughput measurement.

## 5. Proposed amendments for the coordinator

- `implementation-plan-0.2.0.md`, A2: mark as implemented for polarized ray
  hits, linking this report.
- `plan-2026-12.md`, D1: state that a response projects the refracted field, and
  that the footprint already carries the geometric cosine.
- `results.md`: add the checks of section 3.
- Follow-up, after O1 lands: an optional `ProjectingSensor` on
  `CoherenceDetector`, replacing the rotated field density with the projected
  one inside each existing isolation group.
