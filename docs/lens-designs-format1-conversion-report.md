# Lens-Design Literature to Taffeta Format 1 — Conversion Report

- **Date:** 2026-12-22
- **Workspace:** `D:\User\Documents\Rust\Taffeta`
- **Converter:** `crates/taffeta-literature`
- **Exporter:** `crates/taffeta/src/format1.rs`
- **Local data root:** `literature/lens-designs` (git-ignored)
- **Generated output root:** `literature/lens-designs/format1` (git-ignored)
- **Index schema:** `taffeta.literature-index/1`

## 1. Executive summary

The converter walks every design entry in the local `overview.json`, loads the supplied glass catalogues, parses each readable prescription, tries a strict Taffeta lens generator where the geometry fits, and exports each accepted system as `taffeta.component/1` or `taffeta.assembly/1` documents.

Final pass over the 4,556-entry `overview.json`:

| Metric | Count |
|---|---:|
| Total design entries | 4,556 |
| Converted designs | 4,440 |
| Failed designs | 103 |
| Skipped designs (no machine-readable prescription) | 13 |
| Written output sets | 4,469 |
| Component outputs | 178 |
| Assembly outputs | 4,291 |
| Multi-variant converted designs | 23 |
| Extra outputs from variants | 29 |
| Generator matches | 8 (`Singlet` only) |
| AGF glasses loaded | 3,063 from 8 AGF files |
| AGF records skipped | 1 malformed record |

The generated Format 1 tree is local only and is ignored by Git along with the rest of `literature/`. The converter, exporter, and tests are tracked source code.

## 2. Source coverage

| Source | Total | Converted | Failed | Skipped | Outputs | Notes |
|---|---:|---:|---:|---:|---:|---|
| `os-optics-lens` | 2,803 | 2,803 | 0 | 0 | 2,803 | Complete: 2,801 assemblies, 2 components |
| `OpticsDatabase` | 1,227 | 1,212 | 15 | 0 | 1,212 | 1,036 assemblies, 176 components |
| `ZemaxSims` | 148 | 141 | 6 | 1 | 170 | 23 multi-variant entries contribute extra outputs |
| `lensed` | 271 | 226 | 45 | 0 | 226 | Missing set is almost entirely anamorphic cylinders |
| `LensLibrary` | 107 | 58 | 37 | 12 | 58 | Largest share of skipped and instrumental designs |
| **Total** | **4,556** | **4,440** | **103** | **13** | **4,469** | |

Skipped entries are:

- 12 `LensLibrary` `properties-only` entries with no prescription file.
- 1 `ZemaxSims` README entry with no `.zmx` file found (`Zhongyi Mitakon 50mm f/0.95 (M mount version)`).

## 3. What was implemented

### 3.1 Format 1 exporter

`crates/taffeta/src/format1.rs` adds `export_system(system, catalogue, options)` and `ExportOptions`:

- Converts a built `SequentialSystem` into one component document or an assembly plus component documents.
- Splits parts at air gaps. A glass run between air boundaries becomes one component; a cemented stack stays together.
- Keeps:
  - plane, conic, and even/odd asphere geometry;
  - refractive and reflective interactions;
  - clear apertures as circular, rectangular, elliptical, annular, or polygonal Format 1 apertures;
  - glass references with `n_d`/`V_d` fallbacks;
  - axial thicknesses/gaps between surfaces and component instances;
  - stop information as `meta.stop = true` plus the surface aperture.
- Reports approximations and losses in `Format1Export::findings` rather than silently changing geometry.
- Validates each produced component and assembly with the Format 1 validators.

### 3.2 Converter crate

`crates/taffeta-literature` is a workspace crate with a library and CLI:

```sh
cargo run -p taffeta-literature -- --data literature/lens-designs
# optional:
cargo run -p taffeta-literature -- --data <data-root> --out <output-root>
```

Modules:

| Module | Responsibility |
|---|---|
| `source.rs` | ZMX, `.optc`, LensLibrary text, lensed JSON, and os-optics project parsers |
| `glass.rs` | Combined catalogue loader and converter-local AGF parser/evaluator |
| `generator.rs` | Strict generator matching and reconstruction (`Singlet`, `AsphericSinglet`, `Achromat`, `AirSpacedDoublet`, `Apochromat` variants, `Mirror`) |
| `run.rs` | `overview.json` walk, deterministic output layout, findings/index writing |
| `main.rs` | CLI |
| `error.rs` | Converter error type |

### 3.3 Output layout

Each design is written under:

```text
literature/lens-designs/format1/<source>/<slug>_<fnv1a64-hash>/
```

- Single output: `component.json` or `assembly.json` plus referenced `c*.component.json` files.
- Multiple source variants for the same design: `v1/`, `v2/`, … subdirectories.
- `index.json` records source, format, design id, status, reason, generator, generator detail, output paths, findings, warnings, warning count, truncation flag, patent references, and primary patent.

## 4. Format and source-handling decisions

### 4.1 Format 1 semantics and approximations

- **Air gaps split components.** Each manufactured glass run becomes a component; assemblies place those components along the axis.
- **Air-air refractive planes are kept as standalone components.** They have no optical power but can carry a stop/aperture or axial station. There are 178 finding occurrences for such surfaces.
- **Trailing image plane is dropped.** Format 1 stack documents do not model a sensor/image plane. A finding records this (1,403 finding occurrences).
- **Stops have no Format 1 v1 role.** Stop surfaces carry their aperture and `meta.stop = true`, with a finding (4,325 finding occurrences).
- **Coatings are not carried.** Source coating assignments/coatings are omitted with a finding (217 finding occurrences).
- **Non-circular apertures are approximated on load.** The row model carries the bounding semi-diameter; a finding records the approximation.
- **Negative thicknesses and coordinate breaks/dummies are refused at export.** Format 1 version 1 stack documents cannot represent them.
- **Fields are not part of the stack document.** ZMX field points are used by the importer where applicable but are not written into components/assemblies; when a synthetic object row required clearing fields, a finding records the dropped field points.

### 4.2 ZMX-specific handling

- **EVENASPH ordering:** the `taffeta-io` reader treats `PARM 1` = coefficient of r², `PARM 2` = r⁴, and so on (`PARM 8` = r¹⁶), rescales each term for the file's length unit, and the importer passes the coefficients straight to `Row::even_asphere`. The converter no longer patches EVENASPH rows; its former 401 correction findings are gone.
- **XOSPHERE / XASPHERE:** the `taffeta-io` reader normalizes `XDAT`-based extended aspheres (including the normalization radius and `XASPHERE` even-power term indexing) and `PARM`-based `XASPHERE` aliases into even and odd coefficients in `FormatSurface::extended_asphere`. The ZMX writer emits canonical `XOSPHERE`/`XDAT` text that round trips, and the importer carries both term sets through `Row::even_asphere` and `Row::odd_asphere`. The converter no longer normalizes or rebuilds these surfaces; its former 127 extended-asphere findings are gone.
- **Missing object row:** if a file starts directly with a glass/curved surface and a finite thickness, a plane object at infinity is inserted before it. This affected 24 output findings.
- **Missing wavelengths:** files with no WAVM/WAVL fall back to the helium d-line, 587.5618 nm, with a finding (17 occurrences).
- **Final glass-closing plane:** a final plane whose preceding medium is glass is restored to an optical exit surface instead of being left as an image plane.
- **No separate object row with infinite object medium:** object-in-glass rows are entered from air in the exported component with a finding, because Format 1 components are placed in air.

### 4.3 LensLibrary text and `.optc`

- LensLibrary text tables parse the `SURFACE DATA SUMMARY` and `SURFACE DATA DETAIL` sections:
  - diameters become semi-diameters;
  - `EVENASPH` r²…r¹⁶ coefficient lines are loaded;
  - `STO` becomes the stop row;
  - `MIRROR` becomes a reflective row;
  - `IMA` is not emitted as an optical row;
  - glass names resolve through the catalogue, with decimal `nd, vd` tokens modelled as synthetic glasses.
- `.optc` elements parse spherical/planar faces, thickness, spacing, and either material names or `n:`/`v:` synthetic glass data. Adjacent elements with matching radius and zero spacing merge at a cemented interface.

### 4.4 lensed JSON

- Supports `sphere`, `flat`, `stop`, and `asphere` surfaces.
- `coefficients` are shifted behind a zero r² term.
- Glass can be a catalogue name, air/vacuum, `MIRROR`, a constant index, or an `{n, v}` modelled glass.
- `cylinder`, `biconic`, `toric`, and non-empty `oddCoefficients` are refused because the sequential row model does not carry them.

### 4.5 os-optics-lens projects

- Supports both native forms:
  - `COMPOUND` models with ordered members, each member a `SURFACE_SEQUENCE` or `APERTURE_STOP`;
  - separate `components` with `SURFACE_SEQUENCE` models placed along global x using the native `[0.5, 0.5, 0.5, 0.5]` quaternion.
- `clear_radius_mm` becomes the row semi-diameter.
- `aspheric_coefficients` are shifted behind a zero r² term.
- `APERTURE_STOP` members become standalone plane stop rows with the opening radius as their aperture.
- Materials support:
  - `SELLMEIER`,
  - `POWER_SERIES`,
  - `CONSTANT_INDEX`.
- Synthetic `M-nd-vd` Sellmeier materials with no explicit `index_reference` are detected by comparing the raw index at d-line against the printed `nd` and wrapped in `AirScaledMaterial` when dividing by the Edlen air index improves the match.
- The sibling `record.json` supplies the reference wavelength when present.

### 4.6 Glass catalogue loader

The catalogue starts with `taffeta_materials::presets()`, then loads:

| Source | Result |
|---|---:|
| AGF files under `sources/ZemaxSims/_Presets/AGF` | 8 files, 3,063 glasses, 1 malformed record skipped, 0 file errors |
| `.abbe` material maps under `sources/OpticsDatabase/Material Maps` | 4 new glasses |
| `sources/lensed/core/glass.js` fallback table | 0 new names beyond earlier catalogues |

The converter-local AGF parser supports formula codes 1–13, including Extended 2 and Extended 3, with padded 10-slot `CD` lines and decimal formula tokens. Malformed records (for example a coefficient token of `_`) drop only that record.

## 5. Findings in converted outputs

Across 4,469 output records there are 6,185 recorded findings:

| Finding category | Occurrences |
|---|---:|
| Stop role represented by aperture + `meta.stop` | 4,325 |
| Trailing image plane dropped | 1,403 |
| Source coatings omitted or unavailable | 217 |
| Air-spaced plane kept as standalone component | 178 |
| Missing ZMX object row restored | 24 |
| Missing ZMX wavelength defaulted to d-line | 17 |
| Other | 14 |
| ZMX field points dropped on object-row repair | 7 |

These are deliberate, recorded approximations. They mean a converted document is traceable for its geometry/media but is not a full fidelity copy of every annotation in the original source.

## 6. Warnings and ignored source data

Warnings are distinct from findings: they are source data that a reader preserved but did not apply, or import-time conversion notes.

| Warning metric | Value |
|---|---:|
| Total `warning_count` summed over outputs | 103,470 |
| Outputs with at least one warning | 1,422 |
| Outputs with stored warnings truncated at 40 | 1,211 |

The stored warning text is dominated by ZMX operands and solve/pickup fields that `taffeta-io` preserves verbatim but does not apply, for example:

- `MIRR`, `POPS`, `SLAB` records preserved verbatim;
- `CURV`/`DIAM` solve or pickup fields not applied;
- display `UNIT` fields ignored;
- glass names absent from the loaded catalogue and modelled from `nd`/`Vd`;
- image-height field conversions and other import notices.

Because the index caps stored warnings at 40 per output while retaining the full `warning_count`, consumers that need complete diagnostic detail may need a future uncapped or separate diagnostic file.

## 7. Generator matching findings

The generator pass matched only 8 of 4,440 converted designs, all `Singlet`:

- `OpticsDatabase:Optics/Simple/Biconcave.optc`
- `OpticsDatabase:Optics/Simple/Biconvex.optc`
- `OpticsDatabase:Optics/Simple/Capsule.optc`
- `OpticsDatabase:Optics/Simple/Negative Meniscus.optc`
- `OpticsDatabase:Optics/Simple/Plano Concave.optc`
- `OpticsDatabase:Optics/Simple/Plano Convex.optc`
- `OpticsDatabase:Optics/Simple/Positive Meniscus.optc`
- `OpticsDatabase:Optics/Simple/Sphere.optc`

This is expected under the strict verification policy: a generator is accepted only when its reconstructed geometry, gaps, media, and profile match the parsed prescription within tolerance. Most real photographic prescriptions are optimized multi-element systems that do not satisfy a generator's fixed bending/achromat/apochromat constraints exactly. The parsed rows are retained when no generator matches.

The other generator candidates (`AsphericSinglet`, `Achromat`, `AirSpacedDoublet`, `Apochromat` variants, `Mirror`) produced no matches on this corpus.

## 8. Failure breakdown (103 designs)

| Failure category | Count | Main examples / notes |
|---|---:|---|
| Cylindrical / anamorphic lensed surfaces | 44 | All `cylinder` surfaces in `lensed`; includes most anamorphic primes and patent examples |
| PARAXIAL surfaces | 15 | LensLibrary spectrometers/prisms and `.zmx`/`.txt` pairs |
| Mirror return path / negative thickness | 21 | LensLibrary and OpticsDatabase double-pass, catadioptric, telescope, and fold/return-path files |
| Unsupported ZMX/LensLibrary surface types or apertures | 13 | `APER`, `COORDBRK`, `DGRATING`/`TOROGRAT`, `TILTSURF`, `HIDE`, `DATASURF`, `BICONICX`, dummy/reference planes |
| Malformed source record | 6 | OCR/transcription damage such as `_`, `??`, `5AS`, `3.5` in numeric operands |
| Export geometry limitation | 2 | Component ends inside a medium; coordinate-break/tilt surface in a `LensLibrary` ZMX |
| Odd asphere unsupported | 1 | `lensed` photo patent example with odd coefficients |
| Field/conjugate restriction | 1 | `ZemaxSims` finite-conjugate model with angle field |

By source:

- `lensed`: 44 cylinders + 1 odd asphere = 45 failures.
- `LensLibrary`: 37 failures concentrated in spectrometers/prisms, double-pass/mirror systems, and unsupported surface types.
- `OpticsDatabase`: 15 failures, mainly mirror/return-path files plus malformed records and unsupported apertures.
- `ZemaxSims`: 6 failures: `BICONICX` (2), `DATASURF`, `HIDE`, a mirror return path, and a finite-conjugate angle-field entry.
- `os-optics-lens`: 0 failures.

One converted `ZemaxSims` entry, `ZemaxSims:Jupiter/Jupiter-12`, has one failed variant recorded in `variant_errors` while another variant converted. Design-level `status = converted` means at least one variant succeeded; `variant_errors` must be inspected for partial success.

## 9. Known issues, gaps, and technical debt

### 9.1 Format 1 representation gaps

1. **No stop role in Format 1 v1.** Stops are only recoverable via `meta.stop` and the aperture; downstream tools that ignore metadata will not know the stop surface's semantic role.
2. **No image/sensor role.** Trailing image planes are omitted. Sensor plane position, image aperture, and observing model are not represented in exported documents.
3. **No coating transfer.** Coatings are dropped with a finding, not written as named stacks or fallback layers.
4. **No field lists or multi-configuration tables.** Stack documents carry one axial chain and no field set; optimization operands, solves, pickups, and multi-configuration relationships are not exported.
5. **No coordinate breaks/tilts/decenters/dummy rows in exported stacks.** Files requiring them fail export rather than being flattened or approximated.
6. **No absorbing, thin-lens, or diffractive/grating surface export.** Those interactions are refused at export; this blocks spectrometer and some instrument designs even when the source parser understands part of them.
7. **Air-air planes become standalone components.** This preserves stations/apertures but makes an assembly with optically inert single-surface parts; downstream consumers must not assume every component has optical power.
8. **Sequential bridge refuses odd aspheres.** The exporter can emit odd coefficients in `GeometrySpec::Asphere`, but `taffeta::document::component_rows` rejects odd aspheres; `Row`/builder support also needs alignment for full round-trip parity.
9. **Non-rotationally symmetric surfaces are unsupported** across the sequential bridge and exporter: cylinders, torics, biconics, and related anamorphic shapes.

### 9.2 Source parsing and conversion gaps

1. ~~`taffeta-io` ZMX EVENASPH convention mismatch.~~ Resolved upstream: the reader and writer now use `PARM 1` as r² through `PARM 8` as r¹⁶ and rescale by `unit^-(2k-1)`.
2. ~~Extended asphere workaround is converter-local.~~ Resolved upstream: `XOSPHERE`/`XASPHERE` `XDAT` normalization and the `PARM` alias live in `taffeta-io` and the importer carries even and odd terms.
3. **ZMX mirror/double-pass geometry** is partially rejected because negative gaps and return-path legs do not map to a simple positive-gap Format 1 stack. Folded or multi-pass representation remains an open design problem.
4. **Warnings expose unimplemented ZMX semantics.** Solves/pickups (`CURV`, `DIAM`), `MIRR`, `POPS`, `SLAB`, and display-unit fields are preserving-only. If any of these affect the manufactured prescription in a given file, the converted geometry may not match the evaluated source design. This is not detectable from the warning list alone.
5. **Malformed source files are not repaired.** Operator/OCR-damaged numbers cause whole-file failures; only the AGF parser skips malformed individual records.
6. **Object-in-glass / missing-object heuristics are approximate.** Inserting a plane object at infinity and entering from air are pragmatic Format 1 choices and are recorded as findings, but they can differ from the source's intended immersion/object space.
7. **Synthetic glass handling is inference-based.** `M-nd-vd` materials are air-scaled only when the ID/basis supplies a printed `nd` and the comparison is conclusive. Models with unusual naming or non-Sellmeier forms may only be modelled from the raw indices.
8. **Lensed/core/glass.js fallback contributed 0 new glass names.** Either all names were already in the earlier catalogues or none parsed as new; the fallback should not be relied on as an independent catalogue source without a test against the current file layout.
9. **Generator coverage is very narrow.** Only 8 simple `.optc` singlets satisfy strict generator reconstruction. Broad corpus use of `taffeta::lenses` would require looser fitting criteria or optimized generator parameter recovery, with explicit tolerance reporting.
10. **Design-level status hides partial variant success.** One converted record has a failed variant in `variant_errors`.

### 9.3 Index and test gaps

1. **Warning storage is capped** at 40 per output; 1,211 outputs have truncated stored warning lists.
2. **No corpus-level ray-trace parity test.** Exporter tests verify EFL/conic/asphere/spacing round trips on synthetic systems, but the full local corpus is not compared by tracing representative EFL/BFL/spot metrics against original `.zmx`/source evaluations.
3. **No committed golden snapshot** because the source and generated literatures are intentionally git-ignored; counts are reproducible only when the local data tree is present.
4. **Exporter tests do not yet cover** every refusal path (mirror round trip, odd asphere through the sequential bridge, inverted aperture, coating stack findings, non-circular aperture approximation findings, grating/diffractive refusal, and multi-variant output layout).
5. **Real-corpus AGF parsing is only indirectly checked** through conversion counts; unit tests use synthetic AGF records for formulas 12/13 and malformed skipping.

## 10. Validation performed

- `cargo fmt --all`
- `cargo test --workspace`
- `cargo clippy --workspace --all-targets` — clean after final edits
- Targeted rerun after final changes: `cargo test -p taffeta -p taffeta-literature`
- Full conversion rerun:

```sh
rm -rf literature/lens-designs/format1
cargo run -p taffeta-literature -- --data literature/lens-designs
```

Result:

```text
converted 4440 of 4556 designs (103 failed, 13 skipped); wrote 4469 output set(s)
  generator Singlet: 8
index: literature/lens-designs\format1\index.json
```

Test coverage added:

- 4 Format 1 exporter tests:
  - conic + stop + aperture + EFL round trip;
  - even asphere terms + EFL round trip;
  - assembly with air-plane component, gaps, stop metadata, and EFL round trip;
  - helper smoke test.
- 9 converter integration tests:
  - ZMX EVENASPH r² ordering and unit scaling;
  - XOSPHERE / XASPHERE alias and extended terms, including reader/writer round trips;
  - independent check of a real local-corpus EVENASPH LensLibrary prescription against its stated EFL;
  - `.optc` glasses and spacing;
  - LensLibrary text tables;
  - lensed JSON with stop/asphere/modelled glass and cylinder refusal;
  - os-optics compound and separate projects;
  - generator match and rejection;
  - AGF formulas 12/13 and malformed-record skip;
  - end-to-end overview conversion, deterministic output files, schema, counts, patents, failed/skipped entries.

## 11. Recommended next steps

1. **Decide the Format 1 version 2 surface/assembly model.** The highest-impact missing feature is non-rotationally symmetric geometry (cylinders/anamorphic, torics, biconics), followed by return-path/double-pass semantics and coordinate breaks/tilts.
2. **Move ZMX convention fixes upstream.** Fix EVENASPH r² ordering and extended asphere normalization in `taffeta-io`/importer with compatibility tests; keep converter patches only as migration aid.
3. **Define how ignored ZMX solves/pickups are handled.** Either prove they do not affect geometry, implement the common ones, or require explicit rejection when they do; at minimum separate high-fidelity warnings from display/barrel metadata warnings.
4. **Add corpus-level regression and parity checks.** Record checksums/counts for the local snapshot and ray-trace a curated subset of converted designs against source metrics to catch silent geometry drift.
5. **Expand generator matching carefully.** Add parameter recovery for common singlet/doublet/triplet families with explicit fit residuals in the index.
6. **Consider an instrument-design path.** Spectrometer/prism/grating and `PARAXIAL` designs need a different representation (folded/multi-branch or non-sequential) rather than being forced into a single axial stack.
7. **Improve partial-variant reporting.** Make it explicit at the design level or add `partial` status so consumers do not miss `variant_errors`.
8. **Expand exporter refusal tests** to lock down the intentionally unsupported cases and findings behavior.

## 12. Provenance note

This report describes local conversion of five source repositories gathered under `literature/lens-designs/sources/` (details and licensing notes are in `literature/lens-designs/README.md`). No data was scraped from `photonstophotos.net`; the collection uses repositories that already redistribute or cite transcriptions, including Claff-permitted examples and repositories recording Claff-prepared files. Nothing under `literature/` is committed or redistributed by Taffeta.
