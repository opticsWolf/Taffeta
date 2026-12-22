# Glass Naming Policy, Vendor-Catalogue Mapping, and Classic-vs-N Audit

- **Date:** 2026-12-22
- **Workspace:** `D:\User\Documents\Rust\Taffeta`
- **Corpus:** `literature/lens-designs` (local, git-ignored)
- **Generated output:** `literature/lens-designs/format1` (local, git-ignored)
- **Companion report:** [lens-designs-format1-conversion-report.md](lens-designs-format1-conversion-report.md)

This document records the Task 3 policy and conversion changes: no shortcut
aliases for classic glasses, a dispersion-checked vendor-catalogue mapping for
source glass identifiers, the classic-vs-N audit, and the before/after corpus
statistics.

## 1. Policy

- **No shortcut aliases.** Classic glass names are distinct glasses from their N
  successors. `BK7` is never an alias of `N-BK7`; `SK16` is never an alias of
  `N-SK16`; `F2` is the classic Schott fit, not `N-F2`.
- **Exact classic entry wins.** If a loaded catalogue has an entry under the
  classic spelling (`BK7`, `SK16`, ...), a prescription using that spelling
  resolves to that exact entry, preserving its catalogue scope.
- **Otherwise keep the classic name.** If no classic entry is loaded and the
  source supplies usable `n_d`/`V_d` hints, the material is modelled from those
  hints (or as a constant index when only `n_d` is present) and keeps the classic
  name. A catalogue containing only `N-SK16` must not silently satisfy `SK16`.
- **True synonyms only.** Explicit aliases are reserved for the same material
  under a genuine alternative name. `SiO2` is the chemical-formula synonym of
  `fused silica`, pointing at the same material instance; it is not a shortcut
  between different glass families.
- **Vendor identifiers need evidence.** A source name with a known vendor prefix
  (`HIKARI_...`, `OHARA_...`, `CDGM_...`, ...) is mapped to an unprefixed
  catalogue entry only inside that vendor's catalogue scope and only when the
  two dispersion curves agree across the comparison span. A mismatch or missing
  entry keeps the source material under its original name and records a finding.
- **Placeholders never map.** `___BLANK`, `M-*`, `MODEL_*`, and `glass(...)`
  source names are never mapped by nearest `n_d`/`V_d` or by name. Valid
  `___BLANK` hints are modelled under the name `___BLANK`; an unnamed `___BLANK`
  with no usable index above 1 is air and is reported as ignored data.
- **Format 1 carries scope and fallback.** When an exported material is a
  catalogue entry, the exporter emits `MediumRef::ScopedRef` with the owning
  catalogue, its registered entry name, and an `nd`/`Vd` fallback. Materials that
  are modelled or otherwise outside the catalogue are exported as `Inline`.
- **No hidden guesses.** `.optc` generic names (`Common/Crown`, `Common/Water`,
  `Materials/water`) are refused rather than hardcoded to `N-BK7` or a synthetic
  water glass. Slash-tail name stripping was removed as well.

## 2. Pipeline, Code Locations, and Scoping

The converter pipeline and the relevant locations are:

| Stage | Code | Behaviour |
|---|---|---|
| Catalogue loading | `crates/taffeta-literature/src/glass.rs` | Starts from `taffeta_materials::presets()`, then loads the 8 local AGF files (3,063 glasses, 1 malformed record skipped), 4 `.abbe` material-map glasses, and the fallback lensed table (0 new names). |
| Source parsing | `crates/taffeta-literature/src/source.rs` | Parses ZMX, `.optc`, LensLibrary text, lensed JSON, and os-optics-lens projects. Unknown material names in `.optc` are errors; os-optics media go through the mapping module. `POWER_SERIES` uses the source's `n²` law (`PowerSeries::new(true)`). |
| Vendor mapping | `crates/taffeta-literature/src/mapping.rs` | Normalizes known vendor prefixes, resolves candidates in the vendor's catalogues, checks dispersion over 400–1000 nm, and records accepted/rejected findings. Called by `parse_os_optics`. |
| ZMX import | `crates/taffeta/src/import/mod.rs`, `glass.rs` | Resolves names by exact spelling then ASCII-case-folded lookup in GCAT order; no classic-to-N redirection. Modelled glasses are cached by lower-case name **and** `n_d`/`V_d` bits, so repeated `___BLANK` records with different hints stay distinct. Air placeholders and comma-decimal hints are handled explicitly. |
| Format 1 export | `crates/taffeta/src/format1.rs` | `medium_ref()` uses `MaterialLibrary::locate()` pointer identity to emit `ScopedRef { ref, catalogue, fallback }` for catalogue-owned materials and `Inline { name, nd, vd }` otherwise. |
| Lookup helpers | `crates/taffeta-core/src/material/library.rs` | `MaterialLibrary::matches(name)` returns all entries at the winning spelling rank (exact matches first, otherwise ASCII-folded matches) and `locate(material)` returns the owning catalogue and registered name by pointer identity, preferring the material's own display name over an explicit alias. |

Scoping rules for mapping:

- Vendor-prefixed names are searched only in the ordered catalogue scope(s) for
  that prefix; they are not allowed to match an unrelated catalogue.
- Unprefixed names are searched across all loaded catalogues, but only among
  entries with the same spelling (exact first, then ASCII-folded same-spelling
  entries) — never by nearest index or nearest name.
- Placeholders are skipped before any catalogue lookup.
- The owning catalogue recorded in an accepted finding and in `ScopedRef` is the
  catalogue of the winning candidate.

## 3. Vendor Prefixes and Dispersion Check

Vendor prefixes and their ordered catalogue scopes (first existing exact match
wins; `resolve` uses the catalogue name list):

| Source prefix | Candidate catalogue scopes |
|---|---|
| `CDGM_` | `CDGM_Opt`, `Cdgm` |
| `NIKON_HIKARI_` | `NIKON_HIKARI_Opt` |
| `HIKARI_` | `NIKON_HIKARI_Opt`, `Hikari` |
| `NIKON_` | `NIKON_HIKARI_Opt` |
| `OHARA_` | `OHARA_Opt`, `OHARA_OptExt`, `Ohara` |
| `SCHOTT_` | `Schott_Opt`, `Schott` |
| `HOYA_` | `HOYA_Opt`, `Hoya` |
| `SUMITA_` | `Sumita_Opt`, `Sumita` |
| `NHG_` | `NHG_Opt` |

Longer prefixes are checked before shorter prefixes (`NIKON_HIKARI_` before
`HIKARI_` and `NIKON_`). The scope search is exact spelling/folded within the
named catalogues; the unprefixed name is the candidate registered there.

For each candidate, `mapping::map_source_material()` compares the source
material's refractive index with the candidate over **400–1000 nm** on a 10 nm
grid plus the helium d line (587.5618 nm). The recorded metric is the maximum
absolute index difference, `max |dn|`. Acceptance requires:

- both curves are finite at every sample; and
- `max |dn| < 2.0e-5` (strict inequality; `DISPERSION_TOLERANCE = 2.0e-5`).

Among exact-name candidates, the smallest `max |dn|` wins. Findings use the
prefixes `glass mapping accepted:` or `glass mapping rejected:` and record the
source identifier, target entry and catalogue when one exists, and `max |dn|`.
A rejection keeps the source material under its original name (and the exporter
therefore writes it inline). There is no nearest-index fallback.

Inputs to the current corpus produce:

| Result | Occurrences | Distinct source IDs | Notes |
|---|---:|---:|---|
| Accepted | 1,959 | 492 | `max |dn|` max `9.161e-6` (`FCD705` -> `FCD705` in `HOYA_Opt`); median `0`, 1,836 exact-zero comparisons |
| Rejected | 48 | 23 | 40 dispersion mismatches + 8 no-exact-entry; mismatches max `2.733e-2` (`LAK10` in `Schott_Opt`), median `4.8835e-4`; no dispersion-undefined rejections |

Accepted mappings by source prefix / target catalogue:

| Source prefix class | Target catalogue | Accepted |
|---|---|---:|
| `HIKARI_` | `NIKON_HIKARI_Opt` | 376 |
| unprefixed | `OHARA_Opt` | 328 |
| `OHARA_` | `OHARA_Opt` | 317 |
| `CDGM_` | `CDGM_Opt` | 223 |
| unprefixed | `Schott_Opt` | 212 |
| `HOYA_` | `HOYA_Opt` | 124 |
| `SCHOTT_` | `Schott_Opt` | 124 |
| `SUMITA_` | `Sumita_Opt` | 75 |
| unprefixed | `presets` | 69 |
| `OHARA_` | `OHARA_OptExt` | 57 |
| unprefixed | `CDGM_Opt` | 53 |
| unprefixed | `HOYA_Opt` | 1 |

All 2,007 mapping findings occur in `os-optics-lens` outputs; other parsers use
exact catalogue lookup or source models rather than this vendor-prefix mapping.

## 4. Case Classes with Corpus Examples

All examples below come from the generated `literature/lens-designs/format1`
index and documents.

| Case class | Example(s) | Result |
|---|---|---|
| Unprefixed exact catalogue match with matching dispersion | `N-SF2` -> `N-SF2` in `Schott_Opt`; `FCD705` -> `FCD705` in `HOYA_Opt` (`max |dn| = 9.161e-6`) | Accepted, scoped ref |
| Unprefixed same-spelling candidate with dispersion mismatch | `LAK10` -> `LAK10` in `Schott_Opt` (`max |dn| = 2.733e-2`); `H-LAF3B` in `CDGM_Opt` (`7.310e-5`); `LAC7` in `HOYA_Opt` (`6.563e-4`); `N-BK7` and `N-SF11` in `presets` for source curves that differ from the preset fits (`4.578e-4` to `9.459e-4` / `2.271e-3`, 4 and 3 occurrences respectively) | Rejected, kept inline under source name |
| Vendor-prefixed exact vendor match with matching dispersion | `HIKARI_J-FKH1` -> `J-FKH1` in `NIKON_HIKARI_Opt`; `OHARA_S-BSL7` -> `S-BSL7` in `OHARA_Opt`; `CDGM_H-ZK9B` -> `H-ZK9B` in `CDGM_Opt`; `SCHOTT_P-BK7` -> `P-BK7` in `Schott_Opt`; `HOYA_M-TAF1` -> `M-TAF1` in `HOYA_Opt`; `SUMITA_K-LAK14` -> `K-LaK14` in `Sumita_Opt`; `OHARA_S-TIM3` -> `S-TIM3` in `OHARA_OptExt`; `CDGM_H-LAK5A` -> `H-LAK5A` in `CDGM_Opt` | Accepted, scoped ref with fallback |
| Vendor-prefixed name with no exact vendor entry | `CDGM_H-ZF86` -> `H-ZF86`; `CDGM_D-FK61B-25` -> `D-FK61B-25`; `CDGM_QF71GTI` -> `QF71GTI` (8 occurrences across 3 IDs) | Rejected, kept inline under source name |
| Classic name with a loaded classic entry | `BK7` -> `BK7` in `presets` (4 accepted os-optics designs, `max |dn| = 0`); `SCHOTT_BK7` -> `BK7` in `Schott_Opt` | Resolves to classic entry, never N-BK7 |
| Classic name without its own catalogue entry | ZMX `SK16` against a catalogue holding only `N-SK16` | Refused if no hints; modelled as `SK16` from hints if present; never borrows `N-SK16` |
| Placeholder with valid hints | `___BLANK 1 0 1.75520 27.53` in `Panasonic Lumix S Pro 70-200mm F4 OIS.zmx`; `___BLANK 1 0 1.5168 64.2`; repeated `___BLANK` records with distinct hints (`6744570a.zmx`) | Modelled under `___BLANK`; distinct hints are distinct models |
| Placeholder with no usable index | `___BLANK 1 0 1.00000 0.00` (Panasonic surface 20); `___BLANK 1 0 1.0000 0` (Ricoh smc Pentax 17mm F4 Fish-Eye surface 11); `___BLANK 1 0 -1 0` (Zeiss Mirotar f4.5 500mm surface 6) | Treated as air, reported as ignored data; never mapped |
| Placeholder with decimal-comma hint | `___BLANK 1 0 1,5168 64.2` in `Yongnuo YN40mm F2.8N.zmx` surface 12 | Hint parsed as `1.5168`, modelled under `___BLANK` |
| `M-*` / `MODEL_*` / `glass(...)` source placeholders | e.g. `M-1.50000-50.00`, `MODEL_F2`, `glass(nd=1.620040,Vd=36.37)` in unit tests and corpus outputs | Never mapped; remain inline with source name |
| Synthetic/source-only named glasses | `SIG-1.43700-95.10`, `P01`, `COC`, `Untitled`, `S-LAL18N`, `CAF2`, `LZ_TK14`, ... (3,017 slots, 426 distinct names) | Remain inline; no catalogue entry is invented |
| `.optc` generic names and slash tails | `Common/Crown`, `Common/Water`, `Materials/water`; e.g. `Biconcave.optc`, `Capsule.optc`, `Sphere.optc` | Refused as unknown glass (8 failures); hidden mappings removed |

## 5. Classic-vs-N Table

| Glass name | Kind | Definition / behaviour in presets | Never redirected to |
|---|---|---|---|
| `BK7` | Classic | Separate `BK7` entry with its own classic Sellmeier fit (Schott AGF corpus publishes the same terms as `N-BK7`; entries remain distinct) | `N-BK7` |
| `N-BK7` | N successor | `N-BK7` entry with `SellmeierN::bk7()` | `BK7` |
| `SK16` | Classic | Separate `SK16` entry with its own classic Sellmeier fit (same published terms as `N-SK16` in this corpus; distinct entry) | `N-SK16` |
| `N-SK16` | N successor | `N-SK16` entry with `SellmeierN::n_sk16()` | `SK16` |
| `F2` | Classic | `F2` entry with `SellmeierN::f2()` (`n_d` 1.62004, `V_d` 36.37); documented as classic F2, not N-F2 | `N-F2` |
| `SiO2` | True synonym | Explicit alias sharing the `fused silica` material (`Arc` pointer identity) | Not a family shortcut |

Audit points:

- `crates/taffeta-materials/src/presets.rs` no longer creates `BK7`/`SK16` aliases;
  both classic and N entries are literal named materials.
- `SellmeierN::f2()` and `n_sk16()` docs now state classic F2 vs N-SK16
  respectively; `f2()` was already the classic Schott fit and remains so.
- Default lookup is exact spelling first, then ASCII case folded; classic
  spellings are looked up as themselves. Explicit aliases are only true
  synonyms, and `locate()` prefers the material's own name when emitting a
  scoped reference.
- The ZMX importer test suite covers case-insensitive lookup, distinct classic
  `BK7`/`SK16`, classic exact entry winning, refusal when only the N successor
  is loaded, and modelling under the classic name from hints.

## 6. Changes, Presets Audit, and Removed Hidden Mappings

Code changes in this task:

- `crates/taffeta-literature/src/mapping.rs` (new): vendor-prefix scopes,
  placeholder exclusion, 400–1000 nm dispersion comparison, strict `< 2e-5`
  tolerance, accepted/rejected findings with `max |dn|`.
- `crates/taffeta-literature/src/source.rs`: removed `canonical_catalogue_material`
  slash-tail stripping (renamed exact `catalogue_material`); removed `.optc`
  `Common/Crown` -> `N-BK7` hardcode and `Common/Water` / `Materials/water`
  synthetic mappings; fixed `.optc`/os-optics `POWER_SERIES` to `n²`
  (`PowerSeries::new(true)`); os-optics now calls the mapping module and keeps
  findings.
- `crates/taffeta/src/import/mod.rs`: modelled cache keys include lower-case name
  plus exact `nd`/`Vd` bits; cached source kinds are preserved; row bindings are
  tracked by `Arc` identity to share keys without inserting modelled materials
  under their original names; blank-air and ignored-data reporting added.
- `crates/taffeta/src/import/glass.rs`: docs and `is_blank_air()` recognize the
  unnamed air placeholder; classic names are never aliased to N successors.
- `crates/taffeta-io/src/model.rs`: `FormatGlass::index_hint()` / `abbe_hint()`
  accept decimal-comma tokens while leaving arguments verbatim for round trips.
- `crates/taffeta/src/format1.rs`: catalogue-owned materials export as
  `MediumRef::ScopedRef` with fallback; unmatched/modelled media stay `Inline`.
- `crates/taffeta-core/src/material/library.rs`: added `matches()` and `locate()`.
- `crates/taffeta-materials/src/presets.rs` and `dispersion.rs`: separate classic
  entries, true `SiO2` synonym, corrected docs.
- Tests updated/added across `taffeta-core`, `taffeta-materials`, `taffeta-io`,
  `taffeta`, `taffeta-seq`, and `taffeta-literature` (see companion report).

Presets audit result: classic `BK7`, `SK16`, `F2` are present under their own
names; N counterparts are separate; `SiO2` remains only as the fused-silica
synonym. No alias shortcuts remain in `presets()`.

## 7. Before/After Stats and Top-20 Unresolved Inline Glasses

### 7.1 Conversion totals

Baseline is the post-Task-2/pre-Task-3 generated snapshot; after is the current
conversion with the same local data tree.

| Metric | Before Task 3 | After Task 3 | Change |
|---|---:|---:|---:|
| Total design entries | 4,556 | 4,556 | 0 |
| Converted designs | 4,440 | 4,432 | -8 |
| Failed designs | 103 | 111 | +8 |
| Skipped designs | 13 | 13 | 0 |
| Written output sets | 4,469 | 4,461 | -8 |
| Component outputs | 178 | 170 | -8 |
| Assembly outputs | 4,291 | 4,291 | 0 |
| Multi-variant converted designs | 23 | 23 | 0 |
| Extra outputs from variants | 29 | 29 | 0 |
| Generator matches | 8 (`Singlet` only) | 0 | -8 |
| AGF glasses loaded | 3,063 / 8 files | 3,063 / 8 files | 0 |

The eight fewer converted designs are the `.optc` files that name
`Common/Crown`, `Common/Water`, or `Materials/water`; those hidden mappings were
removed. The four ZMX files affected by the cache fix remain converted after
handling air placeholders and the decimal-comma hint correctly.

Medium-slot breakdown (top-level component `medium` plus non-null `medium_after`
on surfaces, across all component documents):

| Medium slot class | Before | After | Change |
|---|---:|---:|---:|
| Total medium slots | 91,397 | 91,380 | -17 |
| Catalogue-resolved (`Ref` -> `ScopedRef`) | 5,449 `Ref` (591 distinct) | 8,557 `ScopedRef` (857 distinct catalogue/ref pairs) | +3,108 |
| Inline total | 85,948 | 82,823 | -3,125 |
| `M-*` inline | 34,608 | 34,608 | 0 |
| `___BLANK` inline | 21,440 | 21,436 | -4 |
| `MODEL_*` inline | 16,258 | 16,258 | 0 |
| Named unresolved inline | 6,137 (818 distinct) | 3,017 (426 distinct) | -3,120 |
| Vacuum inline | 4,334 | 4,337 | +3 |
| `glass(nd,Vd)` inline | 3,171 | 3,167 | -4 |

After scoped references by catalogue: `Schott_Opt` 2,728, `OHARA_Opt` 1,411,
`NIKON_HIKARI_Opt` 1,286, `Sumita_Opt` 928, `CDGM_Opt` 801, `HOYA_Opt` 654,
`OHARA_OptExt` 395, `presets` 210, `NHG_Opt` 144.

### 7.2 Mapping and findings

- Mapping findings: 1,959 accepted + 48 rejected = 2,007.
- Total output findings: 6,185 -> 8,185 (+2,000 net: +1,959 accepted, +48
  rejected, -8 removed hidden `.optc` findings, +1 recovered image-plane
  finding).
- Output `warning_count` sum: 103,470 -> 114,610; outputs with at least one
  warning 1,422 (unchanged); outputs whose stored 40-warning list is truncated
  1,211 -> 1,233. The increase comes from correctly reporting `GlassModelled`
  for each repeated placeholder surface rather than only the first cached use,
  plus the blank-air ignored-data reports.

Final findings by category:

| Finding category | After Task 3 |
|---|---:|
| Stop role represented by aperture + `meta.stop` | 4,325 |
| Trailing image plane dropped | 1,404 |
| Source coatings omitted | 217 |
| Air-spaced plane kept as standalone component | 178 |
| Vendor mapping accepted | 1,959 |
| Vendor mapping rejected | 48 |
| Missing ZMX object row restored | 24 |
| Missing ZMX wavelength defaulted to d-line | 17 |
| ZMX field points dropped on object-row repair | 7 |
| Other (final glass-closing plane 2 + object in `___BLANK` 4) | 6 |

### 7.3 Top-20 unresolved inline glasses

Counted by inline medium-slot occurrences across generated component documents;
426 distinct named unresolved inline glasses remain.

| Rank | Inline glass name | Slots |
|---:|---|---:|
| 1 | `SIG-1.43700-95.10` | 119 |
| 2 | `P01` | 84 |
| 3 | `SIG-1.85451-25.15` | 78 |
| 4 | `P02` | 67 |
| 5 | `SIG-1.49700-81.61` | 58 |
| 6 | `SIG-1.85135-40.10` | 44 |
| 7 | `P03` | 44 |
| 8 | `P09` | 41 |
| 9 | `COC` | 40 |
| 10 | `P06` | 40 |
| 11 | `SIG-1.98612-16.48` | 40 |
| 12 | `SIG-1.80610-40.73` | 38 |
| 13 | `SIG-1.77047-29.74` | 38 |
| 14 | `SIG-2.00100-29.13` | 38 |
| 15 | `P04` | 37 |
| 16 | `P05` | 37 |
| 17 | `P08` | 37 |
| 18 | `Untitled` | 36 |
| 19 | `S-LAL18N` | 35 |
| 20 | `P07` | 35 |

## 8. Open Issues and Extension

- **Remaining unresolved inline names.** 3,017 named slots (426 distinct names)
  still have no catalogue entry and are exported inline. They include synthetic
  source names (`SIG-...`, `P01`-`P09`), opaque names (`Untitled`, `COC`), and
  catalogue-style names absent from the loaded local catalogues (`S-LAL18N`,
  `CAF2`, `LZ_TK14`, `G188815`, ...). A future catalogue expansion
  or explicit source-specific vendor scope could resolve some of them.
- **Rejected dispersion-checked IDs.** 23 distinct source identifiers were
  rejected: `H-LAF3B`, `H-ZF4A`, `H-ZF7LA`, `N-BK7`, `CDGM_D-FK61B-25`,
  `CDGM_QF71GTI`, `N-LASF31A`, `N-SF11`, `CDGM_H-ZF86`, `LAC7`, `LAK10`,
  `H-K51`, `BK10`, `FDS9`, `KZFS4`, `LAK14`, `NBFD5`, `SK14`, `F5`, `LAFN21`,
  `SF15`, `H-ZBAF50`, `H-ZF10`. They remain under their source names by design;
  resolving them requires an authoritative matching source curve or melt data,
  not a nearest-index fit.
- **Scope of vendor mapping.** The dispersion-checked prefix mapping currently
  runs in the os-optics-lens parser. Other formats either use exact catalogue
  lookup (ZMX import, `.optc`, LensLibrary, lensed) or source models; extending
  the same mapping helper to a future parser should reuse `mapping.rs` and its
  placeholder/scope rules rather than adding format-specific hardcodes.
- **Classic entries in external catalogues.** The built-in presets contain
  separate classic `BK7`/`SK16` entries, and the loaded Schott AGF catalogue has
  its own entries. Future AGF/catalogue loaders must preserve classic and N
  records as distinct entries and avoid reintroducing aliases at load time.
- **Format 1 medium coverage.** Scoped references with fallback are emitted for
  all catalogue-resolved media, but `ScopedRef` does not validate that a
  downstream consumer honours the requested catalogue if multiple catalogues
  register the same name. The exporter records the catalogue, and validation of
  cross-catalogue resolution remains a consumer/format-v1-v2 question.
- **Placeholder semantics.** `___BLANK` with no index above 1 is now treated as
  air; this matches the observed Zemax corpus but is a convention. Other
  placeholder names (`M-*`, `MODEL_*`, `glass(...)`) remain opaque source
  models and are never mapped.
