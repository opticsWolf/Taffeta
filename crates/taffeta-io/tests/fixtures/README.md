# Test fixtures

Every `.zmx` here is a preset design copied from OpticsLab, a real
OpticStudio file copied from Optiland's test set, or a file written for this
crate. They are test inputs, not source code.

## `cooke_triplet_f4_5.zmx`, `double_gauss_f2_0.zmx`, `plano_convex_100mm.zmx`, `cooke_triplet_benchmark.zmx`

The `*_ZMX` string constants of `presets.rs` from **OpticsLab @ c17e08a5**
(`crates/optics-formats/src/presets.rs`), copied unchanged except that the
string's leading newline is dropped. MIT OR Apache-2.0.

Adapted from OpticsLab's preset designs; the same text is also collected at
`collect/seq/src/opticslab/crates/optics-formats/src/presets.rs`.

## `lens1`, `lens2`, `lens_offset_aperture`, `inactive_wavelengths`, `simple_fold_mirror_up`, `one_mirror_up_45deg`, `lens_floa`, `circular_aperture_example_with_aperture`, `flat_transmission_grating`

Copied byte for byte from **Optiland @ 031cca3**, `tests/zemax_files/`
(MIT, © 2024 Kramer Harrison). They are what OpticStudio itself writes, so they
exercise what no ported parser test did:

| File | What it is for |
|---|---|
| `lens1.zmx` | UTF-8, `GLAS` records with `nd`/`vd` hints, header records this crate does not read |
| `lens2.zmx` | UTF-16 LE with a byte-order mark, `TYPE EVENASPH`, `FLAP`, `DIAM` solvers |
| `lens_offset_aperture.zmx` | `CLAP 1.5 12.5` with `OBDC 2.25 -3.5`: an offset annular aperture |
| `inactive_wavelengths.zmx` | `FTYP` declaring one active wavelength with five `WAVM` records |
| `simple_fold_mirror_up.zmx` | UTF-16, a fold mirror (`GLAS MIRROR`) and a 45° coordinate break |
| `one_mirror_up_45deg.zmx` | UTF-16, two coordinate breaks and 24 wavelength slots |
| `lens_floa.zmx` | `FLOA` (floating stop), preserved and flagged rather than applied |
| `circular_aperture_example_with_aperture.zmx` | UTF-16, 24 surfaces and a clear aperture |
| `flat_transmission_grating.zmx` | UTF-16, `TYPE DGRATING`: 0.2 lines per micrometre in order −1 on the back of an N-BK7 plate |

## `unit_mm.zmx`, `unit_cm.zmx`, `unit_m.zmx`, `unit_in.zmx`

Written for this crate: one plano-convex even-asphere lens expressed in four
length units. `tests/units.rs` checks that all four read as the same lens.

## `asphere_iso_8859_1.zmx`

Written for this crate: an invented even asphere laid out like an OpticStudio
catalogue dump (`COAT`, `FLAP`, `PARM`, 24 `WAVM` slots), encoded in ISO-8859-1
with CRLF line ends, with `Ø`, `µ`, `°`, `±`, `ö` and `ß` in its name.
`tests/latin1.rs` checks the single-byte decoding and the round trip. It
replaces a vendor catalogue file that was not ours to license.

Read the fixtures through `tests/common/mod.rs`, which decodes the bytes before
parsing, because several of the real files are UTF-16.
