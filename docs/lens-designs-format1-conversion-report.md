# Lens-Design Literature to Taffeta Format 1 — Conversion Report

- **Date:** 2026-12-22
- **Workspace:** `D:\User\Documents\Rust\Taffeta`
- **Converter:** `crates/taffeta-literature`
- **Exporter:** `crates/taffeta/src/format1.rs`
- **Local data root:** `literature/lens-designs` (git-ignored)
- **Generated output root:** `literature/lens-designs/format1` (git-ignored)
- **Index schema:** `taffeta.literature-index/1`
- **Glass policy and mapping audit:** [glass-mapping.md](glass-mapping.md)

## 1. Executive summary

The converter walks every design entry in the local `overview.json`, loads the supplied glass catalogues, parses each readable prescription, tries a strict Taffeta lens generator where the geometry fits, and exports each accepted system as `taffeta.component/1` or `taffeta.assembly/1` documents.

Final pass over the 4,556-entry `overview.json`:

| Metric | Count |
|---|---:|
| Total design entries | 4,556 |
| Converted designs | 4,480 |
| Failed designs | 63 |
| Skipped designs (no machine-readable prescription) | 13 |
| Written output sets | 4,509 |
| Component outputs | 172 |
| Assembly outputs | 4,337 |
| Multi-variant converted designs | 23 |
| Extra outputs from variants | 29 |
| Generator matches | 1 (`Singlet`, `Sphere.optc`) |
| AGF glasses loaded | 3,063 from 8 AGF files |
| AGF records skipped | 1 malformed record |
| `.mtrl` files loaded | 1,805 files / 1,806 material entries (1 alias), 0 skipped |
| `.abbe` material-map glasses loaded | 4 |
| `lensed/core/glass.js` fallback new names | 0 |

The latest pass keeps the no-shortcut glass policy and retains sourced `.mtrl`
water loading, all-candidate raw/air-scaled mapping over validity-clipped spans,
the EVENASPH parity audit, and the Phase 7 geometry work. It also removes the
duplicate classic `BK7`/`SK16` presets: the built-ins now ship only `N-BK7`,
`N-SK16` and the genuine classic `F2`, with primary Schott 2025 datasheet and
CC0 refractiveindex.info citations (`N-BK7.yml`, `N-SK16.yml`, `F2.yml`), and
updates own code, tests, catalogue and docs to name `N-BK7`/`N-SK16` explicitly.
See [glass-mapping.md](glass-mapping.md) for the policy, code map, case classes,
classic-vs-N audit, mapping statistics, before/after totals, and the preset
removal's 40-slot / 10-design resolution impact.

Relative to the pre-Task-3 snapshot, six fewer `.optc` designs convert because
their `Common/Crown` material has no definition in the source tree. The two
`.optc` designs that the Task 3 snapshot had refused for water names
(`Capsule.optc` and `Sphere.optc`) are restored by modelling `Common/Water`
and `Materials/water` from the cited source `OpticsDatabase/Materials/Common/Water.mtrl`;
the six remaining `.optc` refusals are all `Common/Crown`. The four ZMX files
with invalid `___BLANK` records remain converted after treating the pure air
placeholders as air and parsing the decimal-comma hint in Yongnuo
`YN40mm F2.8N.zmx`. The importer cache keys modelled glasses by source name
and hint values, and the exporter emits `MediumRef::ScopedRef` for every
catalogue-owned material.

The generated Format 1 tree is local only and is ignored by Git along with the rest of `literature/`. The converter, exporter, and tests are tracked source code.

## 2. Source coverage

| Source | Total | Converted | Failed | Skipped | Outputs | Notes |
|---|---:|---:|---:|---:|---:|---|
| `os-optics-lens` | 2,803 | 2,803 | 0 | 0 | 2,803 | Complete: 2,801 assemblies, 2 components; mapping findings live here |
| `OpticsDatabase` | 1,227 | 1,206 | 21 | 0 | 1,206 | 1,036 assemblies, 170 components; 15 prior failures + 6 `Common/Crown` `.optc` refusals; `Capsule.optc` and `Sphere.optc` restored from source water `.mtrl` |
| `ZemaxSims` | 148 | 143 | 4 | 1 | 172 | 23 multi-variant entries contribute extra outputs; the 2 `BICONICX` anamorphic adapters convert since Phase 7 Part A |
| `lensed` | 271 | 270 | 1 | 0 | 270 | Anamorphic `cylinder` surfaces convert since Phase 7 Part A; the one remaining failure is an odd-asphere patent example |
| `LensLibrary` | 107 | 58 | 37 | 12 | 58 | Largest share of skipped and instrumental designs |
| **Total** | **4,556** | **4,480** | **63** | **13** | **4,509** | |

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
  - catalogue-scoped glass references (`MediumRef::ScopedRef` with owning catalogue and `nd`/`Vd` fallback) when the material is owned by the loaded catalogue, and inline media otherwise;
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
| `mapping.rs` | Dispersion-checked vendor-prefix and all-candidate exact-name mapping for source glass identifiers |
| `glass.rs` | Combined catalogue loader (presets, AGF, `.abbe`, `.mtrl`, lensed fallback) and converter-local AGF parser/evaluator |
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
- **Air-air refractive planes are kept as standalone components.** They have no optical power but can carry a stop/aperture or axial station. There are 179 finding occurrences for such surfaces.
- **Trailing image plane is dropped.** Format 1 stack documents do not model a sensor/image plane. A finding records this (1,404 finding occurrences).
- **Stops have no Format 1 v1 role.** Stop surfaces carry their aperture and `meta.stop = true`, with a finding (4,325 finding occurrences).
- **Coatings are not carried.** Source coating assignments/coatings are omitted with a finding (217 finding occurrences).
- **Non-circular apertures are approximated on load.** The row model carries the bounding semi-diameter; a finding records the approximation.
- **Negative thicknesses and coordinate breaks/dummies are refused at export.** Format 1 version 1 stack documents cannot represent them.
- **Fields are not part of the stack document.** ZMX field points are used by the importer where applicable but are not written into components/assemblies; when a synthetic object row required clearing fields, a finding records the dropped field points.

### 4.2 ZMX-specific handling

- **EVENASPH ordering:** the `taffeta-io` reader treats `PARM 1` = coefficient of r², `PARM 2` = r⁴, and so on (`PARM 8` = r¹⁶), rescales each term for the file's length unit, and the importer passes the coefficients straight to `Row::even_asphere`. The converter no longer patches EVENASPH rows; its former 401 correction findings are gone. The 401 output records across 394 designs that the old patched converter produced are byte-identical under the old patched converter (`9666f9f`) and the upstream-fix converter (`ab55978`), so no EVENASPH output changed in that before/after comparison. Relative to the current follow-up snapshot, 400 of those 401 remain geometry-identical; the sole geometry difference is `Panasonic Lumix S Pro 70-200mm F4 OIS.zmx`, caused by the Task 3 repeated-`___BLANK` cache and air-placeholder fixes rather than EVENASPH scaling. See §10 for the exact comparison.
- **XOSPHERE / XASPHERE:** the `taffeta-io` reader normalizes `XDAT`-based extended aspheres (including the normalization radius and `XASPHERE` even-power term indexing) and `PARM`-based `XASPHERE` aliases into even and odd coefficients in `FormatSurface::extended_asphere`. The ZMX writer emits canonical `XOSPHERE`/`XDAT` text that round trips, and the importer carries both term sets through `Row::even_asphere` and `Row::odd_asphere`. The converter no longer normalizes or rebuilds these surfaces; its former 127 extended-asphere findings are gone.
- **Missing object row:** if a file starts directly with a glass/curved surface and a finite thickness, a plane object at infinity is inserted before it. This affected 24 output findings.
- **Missing wavelengths:** files with no WAVM/WAVL fall back to the helium d-line, 587.5618 nm, with a finding (17 occurrences).
- **Final glass-closing plane:** a final plane whose preceding medium is glass is restored to an optical exit surface instead of being left as an image plane.
- **No separate object row with infinite object medium:** object-in-glass rows are entered from air in the exported component with a finding, because Format 1 components are placed in air.
- **Glass resolution:** names resolve by exact spelling then ASCII-folded spelling in GCAT order. Classic names (`BK7`, `SK16`) are looked up as themselves and never redirected to `N-BK7`/`N-SK16`; the built-in presets hold no classic `BK7`/`SK16` entries, so a source classic name resolves only to an exact loaded catalogue entry (e.g. a Schott AGF record) or is modelled from the file's hints while keeping the classic name. The only built-in alias is the true synonym `SiO2` for `fused silica`.
- **Repeated placeholder cache fix:** modelled glasses are cached by lower-case name plus the exact `n_d`/`V_d` hint bits, and bindings share row keys by material pointer identity. Repeated `___BLANK` records with different hints therefore stay distinct instead of reusing the first fit. The real-corpus `6744570a.zmx` regression now matches its stated EFL 7.271731 mm.
- **Blank placeholders and decimal commas:** an unnamed `___BLANK` whose hints carry no index above 1 (`1.00000 0.00`, `-1 0`) is treated as an air gap and reported as ignored data; valid `___BLANK` hints remain modelled under `___BLANK`. `FormatGlass` hint parsing accepts decimal-comma tokens such as `1,5168` while preserving the original argument text for round trips.

### 4.3 LensLibrary text and `.optc`

- LensLibrary text tables parse the `SURFACE DATA SUMMARY` and `SURFACE DATA DETAIL` sections:
  - diameters become semi-diameters;
  - `EVENASPH` r²…r¹⁶ coefficient lines are loaded;
  - `STO` becomes the stop row;
  - `MIRROR` becomes a reflective row;
  - `IMA` is not emitted as an optical row;
  - glass names resolve through the catalogue, with decimal `nd, vd` tokens modelled as synthetic glasses.
- `.optc` elements parse spherical/planar faces, thickness, spacing, and either material names or `n:`/`v:` synthetic glass data. Adjacent elements with matching radius and zero spacing merge at a cemented interface.
- `.optc` material names keep no hidden shortcuts: `Common/Water` and the legacy spelling `Materials/water` resolve in the `OpticsDatabase` scope from the cited source `OpticsDatabase/Materials/Common/Water.mtrl` (Daimon & Masumura 2007), so `Capsule.optc` and `Sphere.optc` convert. The six `Common/Crown` `.optc` files still fail as unknown glass because the source has no Crown definition; slash-tail name stripping remains removed. Source `POWER_SERIES` coefficients are fitted in `n²` (`PowerSeries::new(true)`).

### 4.4 lensed JSON

- Supports `sphere`, `flat`, `stop`, and `asphere` surfaces.
- `coefficients` are shifted behind a zero r² term.
- Glass can be a catalogue name, air/vacuum, `MIRROR`, a constant index, or an `{n, v}` modelled glass.
- `cylinder` (power along `axis`, default +x) and `biconic` (`radiusX`/`conicX`/`radiusY`/`conicY` in a frame turned by `axis`) are carried as biconic rows since Phase 7 Part A; a frame angle other than 0 or π/2 becomes a z-rotation break, which the exporter then refuses by name. `toric` (not a lensed type) and non-empty `oddCoefficients` are refused.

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
- os-optics `SELLMEIER`, `POWER_SERIES`, and `CONSTANT_INDEX` materials retain the source's declared validity band.
- Source media pass through `mapping::map_source_material()` before insertion: known vendor prefixes are normalized and every exact-name candidate across the vendor scopes (or all loaded catalogues for an unprefixed name) is compared in both the raw source index and the source index divided by dry-air index. The comparison span is 400–1000 nm clipped to the source's declared validity, on a 10 nm grid plus the d line, and needs at least one 10 nm step. The candidate with the smallest `max |dn|` wins; only `max |dn| < 2e-5` is accepted. Ties keep the earliest loaded catalogue. Results are recorded as `glass mapping accepted:`/`rejected:` findings with scope, basis, span, and selection reason; rejected or unmatched names remain under the source identifier.

### 4.6 Glass catalogue loader

The catalogue starts with `taffeta_materials::presets()`, then loads:

| Source | Result |
|---|---:|
| AGF files under `sources/ZemaxSims/_Presets/AGF` | 8 files, 3,063 glasses, 1 malformed record skipped, 0 file errors |
| `.abbe` material maps under `sources/OpticsDatabase/Material Maps` | 4 new glasses |
| `sources/OpticsDatabase/Materials/**/*.mtrl` | 1,805 files, 1,806 material entries (1 legacy alias), 0 skipped, loaded recursively into the `OpticsDatabase` scope by relative path |
| `sources/lensed/core/glass.js` fallback table | 0 new names beyond earlier catalogues |

The converter-local AGF parser supports formula codes 1–13, including Extended 2 and Extended 3, with padded 10-slot `CD` lines and decimal formula tokens. Malformed records (for example a coefficient token of `_`) drop only that record. The `.mtrl` loader reads the refractiveindex.info YAML schema via `parse_refindex`, accepting both `wavelength_range` and the `.mtrl` `range` spelling, and registers the legacy `.optc` spelling `Materials/water` from the same `Common/Water.mtrl` source file under the `OpticsDatabase` scope.

### 4.7 Glass policy and vendor-catalogue mapping

The full policy, scope table, case classes with corpus examples, classic-vs-N
table, presets audit, before/after statistics, and top-20 unresolved inline
glasses are in [glass-mapping.md](glass-mapping.md). In summary:

- `presets()` holds `N-BK7`, `N-SK16`, the genuine classic `F2`, and the true
  `SiO2`/`fused silica` synonym; the duplicate classic `BK7`/`SK16` entries were
  removed, and no shortcut aliases remain. The `N-BK7`/`N-SK16` comments cite
  the SCHOTT 2025 `schott-optical-glass-datasheet-collection-en_2025.pdf` and
  the CC0 refractiveindex.info `specs/schott/optical/N-BK7.yml` and `N-SK16.yml`
  entries, with coefficients verified identical at published precision.
  `SellmeierN::f2()` is cited to the CC0 `specs/schott/optical/F2.yml` entry
  and matches the classic Schott AGF F2 record; classic `F2` is distinct from
  `N-F2`. `mapping.rs` normalizes vendor prefixes (`CDGM_`, `NIKON_HIKARI_`,
  `HIKARI_`, `NIKON_`, `OHARA_`, `SCHOTT_`, `HOYA_`, `SUMITA_`, `NHG_`) and
  compares every exact-name candidate across the vendor scopes (or all loaded
  catalogues for unprefixed names) in both raw and air-scaled bases over
  `400–1000 nm` clipped to source validity (10 nm grid plus d line, at least
  one 10 nm step). Acceptance requires `max |dn| < 2e-5`; the smallest wins,
  ties keep the earliest loaded catalogue. Placeholders `___BLANK`, `M-*`,
  `MODEL_*`, and `glass(...)` are never mapped. In the local corpus: 1,968
  accepted mappings (496 distinct source IDs; 1,962 raw + 6 air-scaled; max
  `max |dn|` `1.858e-5`; 1,821 exact-zero) and 39 rejected (30 dispersion
  mismatches + 8 missing exact vendor entries + 1 insufficient-validity-overlap
  `LAK10`; 18 distinct source IDs; max mismatch `1.844e-4`).
- Pre-removal to post-removal mapping targets: accepted totals move `presets`
  73 -> 63 and `Schott_Opt` 338 -> 348 (ten `BK7` -> `BK7` findings retarget
  from the removed preset classic entry to the loaded Schott AGF classic entry);
  accepted/rejected counts remain 1,968 / 39. The conversion rerun totals are
  unchanged (4,480 converted / 63 failed / 13 skipped / 4,509 output sets).
  Resolution changed for **40 medium slots across 10 os-optics designs**: all
  are `ref = "BK7"` moving `catalogue = "presets"` -> `"Schott_Opt"` with the
  same fallback; two `OpticsDatabase` ZMX warning records additionally drop
  `presets` from the ambiguous `BK7` candidate list (warning-only; 12 index
  design records differ in all). No `presets`-scoped `SK16` slots existed in the
  baseline, and no other medium changed name or catalogue.
- At the time of the prior Task 3 snapshot the mapping counts were 1,959
  accepted and 48 rejected. The follow-up's all-candidate raw/air-scaled
  comparison and validity clipping changed that split to 1,968/39 without
  changing the total of 2,007 mapping findings.
- `format1::export_system()` emits `MediumRef::ScopedRef` with owning catalogue
  and `nd`/`Vd` fallback for catalogue-owned materials (including the sourced
  `Common/Water`/`Materials/water` entries in `OpticsDatabase`), and inline
  media for modelled/unmatched glasses.

## 5. Findings in converted outputs

Across 4,509 output records there are 8,219 recorded findings:

| Finding category | Occurrences |
|---|---:|
| Stop role represented by aperture + `meta.stop` | 4,325 |
| Trailing image plane dropped | 1,404 |
| Source coatings omitted or unavailable | 217 |
| Air-spaced plane kept as standalone component | 179 |
| Vendor mapping accepted (`glass mapping accepted:`) | 1,968 |
| Vendor mapping rejected (`glass mapping rejected:`) | 39 |
| Missing ZMX object row restored | 24 |
| Missing ZMX wavelength defaulted to d-line | 17 |
| Other (final glass-closing plane 1 + object in `___BLANK` 4) | 5 |
| ZMX field points dropped on object-row repair | 7 |

The former 8 OpticExplorer findings came from hidden mappings (`Common/Crown`
to `N-BK7` and water synthetic mappings); those shortcuts are removed. The six
`Common/Crown` `.optc` designs now fail with `unknown glass` because the source
has no Crown definition, while `Common/Water` and `Materials/water` are modelled
from the cited source `Water.mtrl` and convert (`Capsule.optc` and `Sphere.optc`)
with catalogue-scoped refs in `OpticsDatabase`. The mapping findings are
detailed in [glass-mapping.md](glass-mapping.md).

These are deliberate, recorded approximations. They mean a converted document is traceable for its geometry/media but is not a full fidelity copy of every annotation in the original source.

## 6. Warnings and ignored source data

Warnings are distinct from findings: they are source data that a reader preserved but did not apply, or import-time conversion notes.

| Warning metric | Value |
|---|---:|
| Total `warning_count` summed over outputs | 114,610 |
| Outputs with at least one warning | 1,422 |
| Outputs with stored warnings truncated at 40 | 1,233 |

The stored warning text is dominated by ZMX operands and solve/pickup fields that `taffeta-io` preserves verbatim but does not apply, for example:

- `MIRR`, `POPS`, `SLAB` records preserved verbatim;
- `CURV`/`DIAM` solve or pickup fields not applied;
- display `UNIT` fields ignored;
- glass names absent from the loaded catalogue and modelled from `nd`/`Vd`, including repeated `___BLANK` records whose cached source kind is now preserved so every modelled surface is reported (this accounts for the increase in total warning count and stored truncation count);
- image-height field conversions, air-placeholder ignored-data notices, and other import notices.

Because the index caps stored warnings at 40 per output while retaining the full `warning_count`, consumers that need complete diagnostic detail may need a future uncapped or separate diagnostic file.

## 7. Generator matching findings

The generator pass matched 1 of 4,480 converted designs:
`OpticsDatabase:Optics/Simple/Sphere.optc` matched `Singlet` with bending
`0.0`, center thickness `50.0 mm`, focal length `49.99212633115727 mm`, and
glass `Common/Water`. The companion `Capsule.optc` also converts with the
sourced water material, but the thick equiconvex solver picks an alternate
near-coincident root so it is not generator-matched. The six `Common/Crown`
`.optc` files still fail at material lookup before the generator stage. The
other generator candidates (`AsphericSinglet`, `Achromat`, `AirSpacedDoublet`,
`Apochromat` variants, `Mirror`) produced no matches on this corpus.

This count is expected under the strict verification policy: a generator is accepted only when its reconstructed geometry, gaps, media, and profile match the parsed prescription within tolerance. Most real photographic prescriptions are optimized multi-element systems that do not satisfy a generator's fixed bending/achromat/apochromat constraints exactly. The parsed rows are retained when no generator matches.

## 8. Failure breakdown (63 designs)

| Failure category | Count | Main examples / notes |
|---|---:|---|
| PARAXIAL surfaces | 15 | LensLibrary spectrometers/prisms and `.zmx`/`.txt` pairs |
| Mirror return path / negative thickness | 20 | 19 import refusals in LensLibrary and OpticsDatabase double-pass/catadioptric files + 1 negative-thickness export refusal |
| Unsupported ZMX/LensLibrary surface types or apertures | 12 | `APER`, `COORDBRK`/dummy reference planes, `DGRATING`/`TOROGRAT`, `TILTSURF`, `HIDE`, `DATASURF` |

(The 44 lensed `cylinder` refusals and the 2 ZemaxSims `BICONICX` refusals of the previous pass are gone: non-rotational surfaces are carried since Phase 7 Part A.)
| `.optc` generic material names refused | 6 | All `Common/Crown`; hidden mappings removed, water restored from source `.mtrl` |
| Malformed source record | 6 | OCR/transcription damage such as `_`, `??`, `5AS`, `3.5` in numeric operands |
| Export geometry limitation | 1 | `7301707-spherical.zmx`: component ends inside a medium |
| Odd asphere unsupported | 1 | `lensed` photo patent example with odd coefficients |
| Unknown non-placeholder glass | 1 | LensLibrary `Dyson1959.zmx` names `F_SILICA`, absent from the loaded catalogue |
| Field/conjugate restriction | 1 | `ZemaxSims` finite-conjugate model with angle field |

By source:

- `lensed`: 1 failure (the odd-asphere patent example); all anamorphic cylinders convert.
- `LensLibrary`: 37 failures concentrated in spectrometers/prisms, double-pass/mirror systems, and unsupported surface types.
- `OpticsDatabase`: 21 failures = 15 prior failures (mirror/return paths, malformed files, unsupported apertures) + 6 `.optc` `Common/Crown` refusals. `Capsule.optc` and `Sphere.optc` convert using the sourced water material.
- `ZemaxSims`: 4 failures: `DATASURF`, `HIDE`, a mirror return path, and a finite-conjugate angle-field entry. The 2 `BICONICX` anamorphic adapters convert.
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
9. ~~**Non-rotationally symmetric surfaces are unsupported** across the sequential bridge and exporter.~~ Resolved in Phase 7 Part A for biconics/cylinders (rows, document bridge, Format 1 both ways, ZMX `BICONIC`/`BICONICX` both ways) and for toroidal sweeps in rows and ZMX. Still open: Format 1 has no toroidal geometry (the exporter refuses a toroid by name), and paraxial pupils/`F/#`/Seidel sums refuse astigmatic systems explicitly rather than answering per meridian.

### 9.2 Source parsing and conversion gaps

1. ~~`taffeta-io` ZMX EVENASPH convention mismatch.~~ Resolved upstream: the reader and writer now use `PARM 1` as r² through `PARM 8` as r¹⁶ and rescale by `unit^-(2k-1)`. Before/after parity is verified: all 401 output records across 394 designs from the old patched converter (`9666f9f`) are byte-identical under the upstream-fix converter (`ab55978`), with zero EVENASPH outputs changed; the geometry difference of one of those outputs in the current follow-up tree is the unrelated Task 3 blank-hint cache/air fix on `Panasonic Lumix S Pro 70-200mm F4 OIS.zmx`.
2. ~~Extended asphere workaround is converter-local.~~ Resolved upstream: `XOSPHERE`/`XASPHERE` `XDAT` normalization and the `PARM` alias live in `taffeta-io` and the importer carries even and odd terms.
3. **ZMX mirror/double-pass geometry** is partially rejected because negative gaps and return-path legs do not map to a simple positive-gap Format 1 stack. Folded or multi-pass representation remains an open design problem.
4. **Warnings expose unimplemented ZMX semantics.** Solves/pickups (`CURV`, `DIAM`), `MIRR`, `POPS`, `SLAB`, and display-unit fields are preserving-only. If any of these affect the manufactured prescription in a given file, the converted geometry may not match the evaluated source design. This is not detectable from the warning list alone.
5. **Malformed source files are not repaired.** Operator/OCR-damaged numbers cause whole-file failures; only the AGF parser skips malformed individual records.
6. **Object-in-glass / missing-object heuristics are approximate.** Inserting a plane object at infinity and entering from air are pragmatic Format 1 choices and are recorded as findings, but they can differ from the source's intended immersion/object space.
7. **Glass mapping and remaining unresolved inline names.** The vendor/exact-name mapping is dispersion-checked (1,968 accepted, 39 rejected in the local os-optics corpus), but 2,995 named inline slots (421 distinct names) still have no catalogue entry and 18 distinct rejected source identifiers remain (14 dispersion mismatches, 3 missing prefixed exact entries, and narrow-validity `LAK10`); see [glass-mapping.md](glass-mapping.md). Extending the same mapping to other source formats or expanding catalogue coverage remains future work.
8. **Lensed/core/glass.js fallback contributed 0 new glass names.** Either all names were already in the earlier catalogues or none parsed as new; the fallback should not be relied on as an independent catalogue source without a test against the current file layout.
9. **Generator coverage is very narrow.** The strict generator matched 1 design in the final pass (`Sphere.optc` as `Singlet` with sourced water); the six `Common/Crown` `.optc` singlets fail at material lookup and `Capsule.optc` converts but does not match the thick equiconvex root. Broad corpus use of `taffeta::lenses` would require looser fitting criteria or optimized generator parameter recovery, with explicit tolerance reporting.
10. **Design-level status hides partial variant success.** One converted record has a failed variant in `variant_errors`.

### 9.3 Index and test gaps

1. **Warning storage is capped** at 40 per output; 1,233 outputs have truncated stored warning lists.
2. **No corpus-level ray-trace parity test.** Exporter tests verify EFL/conic/asphere/spacing round trips on synthetic systems, and two real LensLibrary `EVENASPH`/`___BLANK` cases now check stated EFL (`9201224a` and `6744570a`), but the full local corpus is not compared by tracing representative EFL/BFL/spot metrics against original `.zmx`/source evaluations.
3. **No committed golden snapshot** because the source and generated literatures are intentionally git-ignored; counts are reproducible only when the local data tree is present.
4. **Exporter tests do not yet cover** every refusal path (mirror round trip, odd asphere through the sequential bridge, inverted aperture, coating stack findings, non-circular aperture approximation findings, grating/diffractive refusal, and multi-variant output layout).
5. **Real-corpus AGF parsing is only indirectly checked** through conversion counts; unit tests use synthetic AGF records for formulas 12/13 and malformed skipping.

## 10. Validation performed

- `cargo fmt --all -- --check` — clean
- `cargo test --workspace` — 1,350 passed, 0 failed, 86 ignored
- `cargo clippy --workspace --all-targets` — clean, 0 warnings
- Full conversion rerun:

```sh
rm -rf literature/lens-designs/format1
cargo run -p taffeta-literature -- --data literature/lens-designs
```

Result:

```text
converted 4480 of 4556 designs (63 failed, 13 skipped); wrote 4509 output set(s)
index: literature/lens-designs\format1\index.json
```

Generated corpus checks:

- 1,968 accepted and 39 rejected `glass mapping` findings (see [glass-mapping.md](glass-mapping.md)); `max |dn|` max `1.858e-5` accepted and `1.844e-4` rejected; 1,962 raw + 6 air-scaled accepted.
- Medium slots: 92,966 total = 9,234 catalogue-scoped references + 83,732 inline, including 2,995 named unresolved inline slots across 421 names; `OpticsDatabase` contributes 4 scoped refs (the two sourced-water component outputs), `presets` 178 and `Schott_Opt` 3,235.
- Generator matches: 1 (`Sphere.optc` as `Singlet`, `Common/Water`).
- `.mtrl`: 1,805 files, 1,806 entries (1 alias), 0 skipped; `Capsule.optc` and `Sphere.optc` convert, six `Common/Crown` `.optc` files still fail with unknown glass.
- EVENASPH parity: compared all 401 outputs whose old findings carried `EVENASPH` (394 designs) between old patched converter `9666f9f` and upstream-fix commit `ab55978`: 401/401 output records, all files byte-identical, 0 changed. Against the current follow-up output, 400/401 are geometry-identical; the only changed geometry is `OpticsDatabase:Optics/Photography/Panasonic/Panasonic Lumix/Panasonic Lumix S Pro 70-200mm F4 OIS.zmx` (`OpticsDatabase/Panasonic_Lumix_S_Pro_70-200mm_F4_OIS_5740e7409154f625/`), from Task 3 repeated-`___BLANK` cache/air handling, not EVENASPH.
- Index and generated documents were inspected for scoped refs, fallbacks, air-placeholder handling, sourced water refs, and the real-corpus `6744570a.zmx` (EFL ~7.271731 mm) and `9201224a.txt` (EFL ~19.95679 mm) checks.

Test coverage added/updated across Tasks 1–follow-up:

- Format 1 exporter tests cover conic + stop + aperture + EFL round trip, even asphere terms, an assembly with an air-plane component, gaps/stop metadata, helper smoke checks, and catalogue-scoped `MediumRef::ScopedRef` with `nd`/`Vd` fallback through the converter integration tests.
- Converter integration tests (17 in `crates/taffeta-literature/tests/convert.rs`):
  - ZMX EVENASPH r² ordering and unit scaling;
  - XOSPHERE / XASPHERE handling and reader/writer round trips;
  - real-corpus `9201224a.txt` EFL and `6744570a.zmx` repeated-`___BLANK` EFL checks (skipped when the local corpus is absent);
  - vendor-prefixed mapping accepted with `ScopedRef` + fallback and max `|dn|` finding;
  - dispersion-mismatched vendor mapping rejected and exported inline;
  - all-candidate raw/air-scaled mapping, tie keeping earliest catalogue, validity-clipped span and narrow-validity refusal;
  - placeholders never mapped even when a catalogue entry has the exact same name;
  - `.optc` catalogue-known/synthetic glasses/spacing, unknown generic `Common/Crown` refusal, sourced water `.mtrl` mappings (`Common/Water`, `Materials/water`), LensLibrary text tables, lensed JSON stop/asphere/modelled glass/cylinder+biconic conversion and `toric` refusal, os-optics compound and separate projects with declared validity retention, generator match/rejection, AGF formulas 12/13 and malformed-record skip, and end-to-end overview conversion/deterministic outputs/patents/counts.
- Glass policy and library tests:
  - `taffeta-materials`: `N-BK7`/`N-SK16` presets with terms verified against the Schott 2025 datasheets and CC0 refractiveindex.info entries, classic `BK7`/`SK16` absent from the presets and never aliased, classic `F2` with the CC0 `specs/schott/optical/F2.yml` citation, `SiO2`/fused-silica synonym, corrected fits and docs; source `Common/Water.mtrl` citation/validity test; `.mtrl` `range` parser test.
  - `taffeta-core`: `matches()` returning all winning-spelling entries and `locate()` ownership by pointer identity.
  - `taffeta-io`: decimal-comma glass hint parsing.
  - `taffeta` import tests: case-insensitive `N-BK7` lookup and classic `BK7`/`SK16` absent from presets, repeated `___BLANK` hints as distinct models, blank-air and decimal-comma handling, named invalid glass still refused, classic `SK16` refused/modelled without borrowing `N-SK16`, explicit classic catalogue entry winning, and external OpticsLab fixtures with `GLAS SK16` imported through a test-local exact classic entry.
  - `taffeta-materials` / `taffeta-literature`: mapping unit tests for acceptance, dispersion rejection, air-scaled basis, validity clipping/narrow refusal, all-candidate comparison and tie handling, and placeholder exclusion.
  - `taffeta-seq`/`taffeta-py`/viewer Cooke references now name `n-sk16`/`N-SK16` explicitly and pin N-SK16 for the recorded d-line constant numbers; comments/provenance state the published design's SK16 crown is modelled with current N-SK16.

## 11. Recommended next steps

1. **Decide the Format 1 version 2 surface/assembly model.** Non-rotationally symmetric geometry (cylinders/anamorphic, biconics) landed in Phase 7 Part A; toroids still have no Format 1 geometry. Next highest impact: return-path/double-pass semantics and coordinate breaks/tilts.
2. **Extend or refine glass coverage.** Reuse `taffeta-literature/src/mapping.rs` if another format exposes vendor-prefixed source media; expand source catalogues or provide authoritative melt data for the 18 rejected source identifiers and the 421 unresolved inline names recorded in [glass-mapping.md](glass-mapping.md).
3. **Define how ignored ZMX solves/pickups are handled.** Either prove they do not affect geometry, implement the common ones, or require explicit rejection when they do; at minimum separate high-fidelity warnings from display/barrel metadata warnings.
4. **Add corpus-level regression and parity checks.** Record checksums/counts for the local snapshot and ray-trace a curated subset of converted designs against source metrics to catch silent geometry drift.
5. **Expand generator matching carefully.** Add parameter recovery for common singlet/doublet/triplet families with explicit fit residuals in the index.
6. **Consider an instrument-design path.** Spectrometer/prism/grating and `PARAXIAL` designs need a different representation (folded/multi-branch or non-sequential) rather than being forced into a single axial stack.
7. **Improve partial-variant reporting.** Make it explicit at the design level or add `partial` status so consumers do not miss `variant_errors`.
8. **Expand exporter refusal tests** to lock down the intentionally unsupported cases and findings behavior.

## 12. Provenance note

This report describes local conversion of five source repositories gathered under `literature/lens-designs/sources/` (details and licensing notes are in `literature/lens-designs/README.md`). No data was scraped from `photonstophotos.net`; the collection uses repositories that already redistribute or cite transcriptions, including Claff-permitted examples and repositories recording Claff-prepared files. Nothing under `literature/` is committed or redistributed by Taffeta.

## 13. Data provenance and licences

| Source | Licence / provenance |
|---|---|
| `os-optics-lens` | MIT (code and records), with per-record third-party notices in `licenses/attributions.json` and `licenses/notice-*.txt`; `licenses/notice-08.txt` is Bill Claff's `Prepared and converted by Bill Claff` notice. |
| `OpticsDatabase` | MIT (`LICENSE.md`); README credits Bill Claff, Mikhail Polyanskiy, Michael Hayford and Katsumoto Ikeda. 1,027 `.zmx` files carry the `NOTE` line `Prepared and converted by Bill Claff` (`is_claff_prepared`). |
| `ZemaxSims` | No licence file (all rights reserved by default); local reference only. Its README says some `.zmx` files come from Bill Claff's Optical Bench Hub, with no per-record marker in the source. |
| `lensed` | Apache-2.0 with its `NOTICE`; the 178 `patents/photo` examples are transcribed from Bill Claff's PhotonsToPhotos Optical Bench and used with permission (`is_claff_transcription`). |
| `LensLibrary` | MIT (Nathan Hagen); includes patent/paper prescriptions and 25 source patent PDFs. |

Corrected Bill Claff-derived record counts (after fixing `is_claff_derived` in `literature/lens-designs/build_overview.py` to test both `notice_paths` and attribution/notes):

| Source | Before | After | Rule(s) |
|---|---:|---:|---|
| `os-optics-lens` | 29 | 590 | 561 records link `licenses/notice-08.txt` (all new) plus 29 attribution/notes mentions of Claff/PhotonsToPhotos (already caught; disjoint from the notice set) |
| `OpticsDatabase` | 1,027 | 1,027 | `is_claff_prepared` from `NOTE` field |
| `lensed` (`patents/photo`) | 178 | 178 | `is_claff_transcription` / `NOTICE` Claff-permission group; other groups 0 |
| `ZemaxSims` | not per-record detectable | not per-record detectable | README statement only; no per-entry Claff marker |

The known per-record total is 1,795 (sources overlap; not globally deduplicated). Converted outputs are not redistributed: nothing under `literature/` is committed. Claff-derived and ZemaxSims-derived outputs must not be published without permission. `overview.json` was regenerated with the corrected 590 os-optics-lens flags; the Format 1 `index.json` schema carries no provenance flags, so no converter output change was needed.
