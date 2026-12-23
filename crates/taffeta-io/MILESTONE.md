# taffeta-io — Zemax `.zmx` reader/writer, first milestone

Report of the `taffeta-io` port (area `beyond`, `collect/beyond/MANIFEST.md` §2c
and §2e, from `optics-formats` and `tpt-optics-io`). Everything below is inside
`crates/taffeta-io/`; no other crate, the root `Cargo.toml`, `Cargo.lock`,
`collect/` or `NOTICE.md` was touched, no dependency was added, and nothing is
committed.

The boundary is in the file's own units, the model in mm and nm:

```text
bytes --text::decode--> str --zmx::read--> FormatOpticalSystem --zmx::write--> str
```

## 1. Modules and public API

| Module | What it is |
|---|---|
| `lib.rs` | crate root: the pipeline above, the units policy and the error policy |
| `error.rs` | `FormatParseError` (`thiserror`): 15 variants, each carrying the 1-based line and, where it applies, the operand; `From<DecodeError>` |
| `text.rs` | `decode(&[u8])`, `DecodeError` (`OddUtf16Length`, `InvalidUtf16`, `InvalidUtf32`) — UTF-8 with or without a byte-order mark, UTF-16 LE/BE, UTF-32 LE/BE, Windows-1252 fallback (tpt, kept with its 10 tests) |
| `model.rs` | the format-neutral DTO: `FormatOpticalSystem` (name, `ENPD`/`FNUM`, `FormatFieldType` + `FormatField`, `FormatWavelength`, primary wavelength, glass catalogs, surfaces, `extra_lines`, `warnings`), `FormatSurface` (index, `COMM`, `NAME`, `SurfaceType`, curvature, thickness, conic, semi-diameter, `FormatGlass`, coating name, stop flag, `PARM` map, `FormatCoordinateBreak` + `CoordinateBreakOrder`, `FormatDiffractionGrating`, `Aperture`, floating-aperture flag, `SurfaceSolves`, `extra_lines`), `SurfaceType` (Standard, EvenAsphere, OddAsphere, ExtendedAsphere, Polynomial, ExtendedPolynomial, Biconic, Toroidal, ToroidalGrating, ZernikeStandardSag, ZernikeFringeSag, QType, Fresnel, ExtendedFresnel, Binary2, Paraxial, Tilted, Gradient1 to Gradient5, CoordinateBreak, DiffractionGrating), `LengthUnit`, `Warning` + `WarningKind` |
| `profile.rs` | `FormatSurface::profile() -> Result<SurfaceProfile, String>`: what the `PARM` and `XDAT` numbers of a surface type mean — shape, ideal lens, grating, diffractive lens or gradient |
| `zmx/mod.rs` | `read(&str) -> Result<FormatOpticalSystem, FormatParseError>`, the operand table and the deferred `PARM` resolution |
| `zmx/write.rs` | `write(&FormatOpticalSystem) -> String`, re-exported as `zmx::write` |

Accessors that make the DTO usable without re-deriving anything: 
`FormatSurface::{new, radius_mm, set_radius_mm, is_mirror,
even_asphere_coefficients}`, `FormatDiffractionGrating::period_mm`,
`FormatGlass::{new, is_mirror, index_hint,
abbe_hint}`, `FormatOpticalSystem::{primary_wavelength, stop}`,
`SurfaceSolves::{is_empty, parameter}`, `SurfaceType::{from_mnemonic, mnemonic}`,
`FieldType::{from_token, token, is_angular}`, `LengthUnit::{parse, mm_per_unit}`.

The model depends on `taffeta-core` only for `Aperture` (the workspace's clear
aperture type, in mm) and not on `taffeta-seq`: conversion into a traceable
system is a later step, and nothing here builds surfaces, geometry or media.

## 2. Defects fixed

The two upstream readers each had holes that changed geometry silently. Every one
below is now either applied or an error naming the line.

| # | Defect | Where | Now |
|---|---|---|---|
| 1 | `UNIT` parsed and never applied, so a CM/M/IN file read as millimetres and gave quietly wrong geometry | OpticsLab `parser.rs` | lengths × unit, curvatures ÷ unit, even-asphere `PARM k` × unit^−(2k−1) (r² first), all converted to mm once at the edge (tpt's rule) |
| 2 | `UNIT` accepted after the first `SURF`, where the scale has no single value | OpticsLab, tpt (tpt errors) | `UnitAfterSurface`, line of the record |
| 3 | Unknown surface `TYPE` silently became `Standard` (`FromStr` with `type Err = Infallible`), i.e. a grating or a freeform traced as a sphere | OpticsLab `model.rs` | `UnsupportedSurfaceType`, with the mnemonic read; (`DGRATING` itself is now read, §7) |
| 4 | Non-zero `PARM` on a `STANDARD` surface stored as if it meant something | OpticsLab | `UnsupportedParameter` (tpt's policy) |
| 5 | A `PARM` with an unparsable index or value silently dropped (`if let (Ok, Ok)`) | OpticsLab | `InvalidInteger`/`InvalidFloat`, and out-of-range indices are errors |
| 6 | Solve and pickup fields on `CURV`/`DISZ`/`CONI`/`DIAM`/`PARM`/`GLAS` dropped by both readers | OpticsLab, tpt | kept verbatim in `SurfaceSolves`, written back, listed in `warnings` |
| 7 | `HIDE` with "Ignore This Surface" set preserved and ignored: the surface stays in the trace | OpticsLab, tpt (both drop it into `extra_lines`) | `IgnoredSurface` |
| 8 | `SPID`/`USAP` apertures unknown to both, so a spider obscuration became a plain disk | OpticsLab, tpt | `UnsupportedAperture` |
| 9 | Aperture decenter `OBDC` unknown to both, so an offset stop vignetted around the axis | OpticsLab, tpt | read into `Aperture::{decenter_x_mm, decenter_y_mm}` |
| 10 | `WAVL`/`WAVM`/`WWGT`/`PWAV`: wavelengths deduplicated to 1e-5 and a dangling `PWAV` clamped onto the last wavelength, silently | OpticsLab | no dedup; a `PWAV` the file does not define warns and leaves the model without a primary |
| 11 | The number of active fields and wavelengths `FTYP` declares truncated the columns without a word | OpticsLab | applied, and `WarningKind::InactiveDataDropped` says how many were dropped |
| 12 | The writer emitted no `UNIT` (millimetres assumed) and no `WAVM` at all, so writing lost every wavelength | OpticsLab `serializer.rs` | `UNIT MM` always, one `WAVM` slot per wavelength, `PWAV` when the model has one |
| 13 | The writer wrote `{:.10}`/`{:.6}`/`{:.4}`, which changed curvatures, thicknesses and asphere terms on every round trip | OpticsLab, tpt (`asphere_coefficients_survive_write_and_parse_exactly`) | shortest round-trip decimal for every number (`asphere_coefficients_survive_write_and_parse_exactly` passes with 1/3 in the coefficients) |
| 14 | Byte decoding was a two-case guess (`UTF-16 LE BOM` else `from_utf8_lossy`, which never fails and mangles) | OpticsLab `parse_zmx_bytes` | `text::decode`, tpt's ten cases including UTF-32 and Windows-1252 |
| 15 | The writer dropped a solver attached to a zero `DIAM`/`CONI`, breaking the round trip of every OpticStudio dump | both | the record is written whenever it has solve fields |

Kept from upstream, deliberately: tpt's error-instead-of-drop policy, its unit
exponent rule, its `INFINITY` thickness, its quoting rule; OpticsLab's
`FormatParseError` shape (line + operand), its `extra_lines` round-trip and its
`FTYP` field/wavelength counts.

## 3. Tests

`cargo test -p taffeta-io`: **102 tests in 9 targets, all passing.**

| Target | Tests | Covers |
|---|---|---|
| `src/text.rs` (unit) | 10 | tpt's ten decoder tests, kept verbatim: UTF-8, BOM, UTF-16 LE/BE, odd length, unpaired surrogate, Windows-1252 fallback and punctuation, UTF-32 LE, invalid code point |
| `tests/errors.rs` | 20 | exact line numbers and variants: `InvalidFloat`, `InvalidInteger`, `MissingOperandValue`, `NonFiniteNumber` (nan/inf/1e999), `UnsupportedSurfaceType`, non-zero `PARM`, `PARM` index out of range, `COORDBRK` index out of range, an unscalable parameter, `SPID`, `HIDE` ignore flag vs clear flag, `InvalidSurfaceIndex`, `UnsupportedMode`, a record outside a surface, `NoSurfaces`, `TextDecode`, a `DGRATING` `PARM` the reader cannot place or a grating missing its density or order, and `junk_never_panics` |
| `tests/units.rs` | 10 | the same lens in MM/CM/M/IN reads as one model (curvature, thickness, conic, semi-diameter, `ENPD`, asphere terms), the per-term exponent rule, `UNIT` after `SURF`, unknown unit, no `UNIT` record, the display-unit tail of `UNIT` |
| `tests/round_trip.rs` | 5 | read → write → read equal for **all 13 fixtures**, twice-written text identical, `UNIT MM` + one `WAVM` per wavelength + no blank line, `extra_lines` at their own level and in order, a hand-built model (asphere, coordinate break, aperture, stop, infinite thickness), the documented polygon approximation |
| `tests/tpt_zmx.rs` | 26 | tpt's 29 `.zmx` tests: 21 ported directly, 5 adapted to the model (`glass_names_are_kept_verbatim_and_not_resolved`, `asphere_terms_follow_the_unit_exponent_rule`, `mirror_marks_the_surface`, `mirror_is_written_as_glas_mirror`, `infinite_object_thickness_is_kept`), 3 not ported because they need a tracer, a sequential system or a glass catalog (`converts_to_sequential_and_traces`, `from_sequential_round_trip`, `unknown_glass_error_suggests_a_near_miss`) |
| `tests/presets.rs` | 6 | the OpticsLab presets: Cooke F/4.5, Double Gauss F/2.0, plano-convex f = 100 mm and the optimization benchmark, their names, apertures, primary wavelength, glass sequence, stop surface, radii and thicknesses, plus round trips |
| `tests/optiland.rs` | 9 | the real OpticStudio files: glass `nd`/`vd` hints, UTF-16 with a byte-order mark, an even asphere with `FLAP`, `CLAP`+`OBDC` offset annular aperture, inactive wavelengths, `GLAS MIRROR` with its hints, coordinate breaks at 45°, `FLOA`, a `DGRATING` with its line density and order, a catalog dump with `COAT`/`FLAP`/`PARM`, a 24-surface dump |
| `tests/latin1.rs` | 2 | the ISO-8859-1 catalogue dump: single-byte decoding and the name round trip |
| `tests/records.rs` | 14 | the rest of the operand table: `WAVL` list and pair forms, `WWGT`, `WAVM` slot and list forms, `FTYP 0` counts, a dangling `PWAV`, every aperture operand (`SQAP`, `ELAP`, `OBSC`, `ELOB`, `SQOB`), `OBDC` without an aperture, `SOLVES`/`PICKUP`, a system `COMM`, toroidal and Forbes parameters, coordinate-break order, the field-column mnemonics, bare `SURF` |

Source: 2 303 lines in `src/`, 1 653 lines in `tests/`.

## 4. Fixtures and their origin

`crates/taffeta-io/tests/fixtures/` (18 `.zmx` files and a `README.md` recording
the provenance of each):

- **OpticsLab @ c17e08a5** (MIT OR Apache-2.0), the `*_ZMX` string constants of
  `crates/optics-formats/src/presets.rs`, copied unchanged (also collected at
  `collect/seq/src/opticslab/crates/optics-formats/src/presets.rs`):
  `cooke_triplet_f4_5.zmx`, `double_gauss_f2_0.zmx`, `plano_convex_100mm.zmx`,
  `cooke_triplet_benchmark.zmx`.
- **Optiland @ 031cca3** (MIT, © 2024 Kramer Harrison), copied byte for byte from
  `tests/zemax_files/`: `lens1.zmx`, `lens2.zmx`, `lens_offset_aperture.zmx`,
  `inactive_wavelengths.zmx`, `simple_fold_mirror_up.zmx`,
  `one_mirror_up_45deg.zmx`, `lens_floa.zmx`,
  `circular_aperture_example_with_aperture.zmx`, `flat_transmission_grating.zmx`.
- **Written for this crate**: `unit_mm.zmx`, `unit_cm.zmx`, `unit_m.zmx`,
  `unit_in.zmx` — one plano-convex even-asphere lens in four units.

Fixtures are read through `tests/common/mod.rs`, which decodes the bytes first,
because six of the Optiland files are UTF-16.

## 5. Clippy

`cargo clippy -p taffeta-io --all-targets`: **0 warnings, 0 errors** for the
crate and its tests. `missing_docs` (workspace lint) is satisfied, and there is
no `unwrap`/`expect` outside test code.

The one warning the build prints is the workspace manifest's `taffeta-io` entry
being an unused *workspace* dependency (`Cargo.toml` line 34) — that is the root
manifest, which this task leaves alone, and it disappears when the next crate
takes `taffeta-io` from the workspace.

## 6. Not in this milestone

Dictionary of operands left for later, all of which are preserved in
`extra_lines` and, where they can change the ray path, listed in `warnings`:
`SCBD`, `MIRR`, `SLAB`, `POPS`, `MEMA`, `FLOA`, `USOL`, `TOL`, `FWGN` and the
rest of OpticStudio's bookkeeping. `OBSC`/`ELOB`/`SQOB` keep the file's radii but
`taffeta_core::Aperture::contains` reads a ring as the transmitting part, so how
a central hole blocks a ray is a question for the conversion step (documented on
`FormatSurface::aperture`). A polygonal aperture has no `.zmx` form and is
written as its covering circle (documented on `zmx::write`, tested). Out of
scope as instructed: CODE V `.seq`, OSLO `.len`, JSON projects, CAD export, and
conversion into `taffeta-seq`.

## 7. Diffraction gratings (`DGRATING`)

The last surface type the reader refused, and the reason the one real file it came
from failed. A `DGRATING` surface keeps its two `PARM` records as
`FormatSurface::diffraction_grating`:

- `PARM 1` is the grating frequency in **lines per micrometre** — per micrometre
  whatever the file's `UNIT`, because a density is not a length, so no rescaling
  applies and the record is exact in any unit. `FormatDiffractionGrating::period_mm`
  inverts it into the period the trace wants.
- `PARM 2` is the diffraction order.

The pair is required: a density that is not positive, a fractional order, a third
parameter, and a surface with no density or no order are all
`UnsupportedParameter` with a message saying what the surface needs, because half
a grating is not a plane. A zero-valued third parameter is tolerated (it changes
nothing) as it is on a `STANDARD` surface. The writer emits the two records back in
index order, in front of any other `PARM`, and every fixture round-trips.

The reading is checked against the file's own geometry rather than a manual:
`flat_transmission_grating.zmx` gives `0.2` and `−1`, i.e. a 5 µm period in order
−1, which at 587 nm is `sin θ = −0.1174` in air — the direction Optiland's
`tests/test_grating.py` records for the same design read as `grating_period = 5.0`
µm, `grating_order = −1`, and 0.2 lines/mm would be a 5000 µm period whose first
order is 0.0067°, a thousandth of it.
