# Glass Naming Policy, Vendor-Catalogue Mapping, and Classic-vs-N Audit

- **Date:** 2026-12-22
- **Workspace:** `D:\User\Documents\Rust\Taffeta`
- **Corpus:** `literature/lens-designs` (local, git-ignored)
- **Generated output:** `literature/lens-designs/format1` (local, git-ignored)
- **Companion report:** [lens-designs-format1-conversion-report.md](lens-designs-format1-conversion-report.md)

This document records the Task 3 glass policy and the follow-up corrections:
no shortcut aliases for classic glasses, a dispersion-checked vendor- and
exact-name mapping that compares every loaded candidate in both raw and
air-scaled source bases over the source's declared validity, source `.mtrl`
material loading for the `.optc` water names, cited Schott/open-fit terms for
N-BK7, N-SK16 and classic F2 (with the duplicate classic BK7/SK16 presets
removed), and the before/after corpus statistics.

## 1. Policy

- **No shortcut aliases.** Classic glass names are distinct glasses from their N
  successors. `BK7` is never an alias of `N-BK7`; `SK16` is never an alias of
  `N-SK16`; `F2` is the genuine classic Schott fit, not `N-F2`. The built-in
  presets ship only the N followers `N-BK7` and `N-SK16` plus classic `F2`:
  there are no `BK7` or `SK16` preset entries (the former classic presets were
  exact duplicates of the N fits and were removed).
- **Exact classic entry wins.** If a loaded catalogue has an entry under the
  classic spelling (`BK7`, `SK16`, ...), a prescription using that spelling
  resolves to that exact entry, preserving its catalogue scope. The local
  Schott AGF supplies such classic entries in `Schott_Opt`; the built-in
  presets do not.
- **Otherwise keep the classic name.** If no classic entry is loaded and the
  source supplies usable `n_d`/`V_d` hints, the material is modelled from those
  hints (or as a constant index when only `n_d` is present) and keeps the classic
  name. A catalogue containing only `N-SK16` (including the presets) must not
  silently satisfy `SK16`; without hints the source name is refused.
- **True synonyms only.** Explicit aliases are reserved for the same material
  under a genuine alternative name. `SiO2` is the chemical-formula synonym of
  `fused silica`, pointing at the same material instance; it is not a shortcut
  between different glass families.
- **Vendor identifiers need evidence.** A source name with a known vendor prefix
  (`HIKARI_...`, `OHARA_...`, `CDGM_...`, ...) is mapped to an unprefixed
  catalogue entry only inside that vendor's catalogue scopes. An unprefixed
  source name is mapped only to catalogue entries with the exact same spelling
  (or ASCII-folded when no exact spelling exists), across **all** loaded
  catalogues. All candidates are compared in both the source's raw index and
  the source index divided by dry-air index. A candidate is accepted only when
  one basis matches within tolerance over the comparison span; the chosen
  catalogue, basis, span, candidate count and selection reason are recorded.
- **Source validity bounds the check.** The comparison span is `400–1000 nm`
  clipped to the source material's declared validity (`valid_band_nm`). A
  declared band covering less than one 10 nm comparison step cannot support a
  dispersion check and the name stays a source model (this is what keeps the
  single-wavelength constant-index `LAK10` model refused).
- **Placeholders never map.** `___BLANK`, `M-*`, `MODEL_*`, and `glass(...)`
  source names are never mapped by nearest `n_d`/`V_d` or by name. Valid
  `___BLANK` hints are modelled under the name `___BLANK`; an unnamed `___BLANK`
  with no usable index above 1 is air and is reported as ignored data.
- **One exception: `MODEL_<glass>_ND1P5_VD40P0`.** Zemax writes the filler
  `1.5 40` after every catalogue glass, and `os-optics-lens` fitted a dispersion
  to it. The converter drops these numbers and looks the glass name up: whole
  name only, with `_` standing for any punctuation. If vendors sell different
  glasses under that name (more than `5×10⁻⁴` apart at F, d or C; for example
  `F2`, `F4`, `LAF20`), Schott's is taken when the design's other names speak
  for it: at least one is sold by Schott or a vendor with the same glass, and no
  vendor with a different glass has more of them. Otherwise, or if no catalogue
  has the name, the filler stays and a finding `glass unresolved:` says why. Of
  329 designs, 275 got all their glasses back (47 with a glass chosen this way)
  and 54 have at least one open glass.
- **Focal lengths in names.** `os-optics-lens` computed them with the filler.
  For the 275 designs the converter puts in the paraxial focal length with the
  real glasses and keeps the old name as `source_name` in the index. The names
  of the 54 open designs are still wrong, and so is the first-order data of all
  329 in `overview.json`.
- **Format 1 carries scope and fallback.** When an exported material is a
  catalogue entry, the exporter emits `MediumRef::ScopedRef` with the owning
  catalogue, its registered entry name, and an `n_d`/`V_d` fallback. Materials
  that are modelled or otherwise outside the catalogue are exported as `Inline`.
- **No hidden guesses, but source data wins.** `Common/Water` and its legacy
  `.optc` spelling `Materials/water` are modelled from the real source file
  `OpticsDatabase/Materials/Common/Water.mtrl` (Daimon & Masumura 2007, cited
  below) in the `OpticsDatabase` scope. `Common/Crown` has no definition in the
  source tree (the `Materials` tree has no Crown `.mtrl`, the `.abbe` maps have
  no `Common/Crown`, and the path map has no entry), so it remains refused
  rather than hardcoded to `N-BK7`. Slash-tail name stripping remains removed.

## 2. Pipeline, Code Locations, and Scoping

The converter pipeline and the relevant locations are:

| Stage | Code | Behaviour |
|---|---|---|
| Catalogue loading | `crates/taffeta-literature/src/glass.rs` | Starts from `taffeta_materials::presets()`, loads the 8 local AGF files (3,063 glasses, 1 malformed record skipped), 4 `.abbe` material-map glasses, 1,805 `.mtrl` source files (1,806 material entries including the `Materials/water` alias, 0 skipped), and the fallback lensed table (0 new names). |
| Source parsing | `crates/taffeta-literature/src/source.rs` | Parses ZMX, `.optc`, LensLibrary text, lensed JSON, and os-optics-lens projects. Unknown material names in `.optc` are errors. `POWER_SERIES` uses the source's `n²` law (`PowerSeries::new(true)`). os-optics `SELLMEIER`, `POWER_SERIES` and `CONSTANT_INDEX` materials retain their declared validity bands. |
| Vendor/exact-name mapping | `crates/taffeta-literature/src/mapping.rs` | Normalizes known vendor prefixes, collects every exact-name candidate across the vendor scopes (or all loaded catalogues for unprefixed names), compares raw and air-scaled source dispersion over `400–1000 nm` clipped to source validity and at least one 10 nm step, and records accepted/rejected findings with chosen catalogue and basis. Called by `parse_os_optics`. |
| ZMX import | `crates/taffeta/src/import/mod.rs`, `glass.rs` | Resolves names by exact spelling then ASCII-case-folded lookup in GCAT order; no classic-to-N redirection. Modelled glasses are cached by lower-case name **and** `n_d`/`V_d` bits, so repeated `___BLANK` records with different hints stay distinct. Air placeholders and comma-decimal hints are handled explicitly. |
| Format 1 export | `crates/taffeta/src/format1.rs` | `medium_ref()` uses `MaterialLibrary::locate()` pointer identity to emit `ScopedRef { ref, catalogue, fallback }` for catalogue-owned materials and `Inline { name, nd, vd }` otherwise. |
| Refractiveindex reader | `crates/taffeta-materials/src/refindex.rs` | Reads the refractiveindex.info YAML schema used by `.mtrl` files; accepts both `wavelength_range` and the `.mtrl` `range` spelling. |
| Lookup helpers | `crates/taffeta-core/src/material/library.rs` | `MaterialLibrary::matches(name)` returns all entries at the winning spelling rank (exact matches first, otherwise ASCII-folded matches); `locate(material)` returns the owning catalogue and registered name by pointer identity, preferring the material's own display name over an explicit alias. |

Scoping rules for mapping:

- Vendor-prefixed names are searched only in the ordered catalogue scope(s) for
  that prefix; they are not allowed to match an unrelated catalogue. Every
  vendor scope that resolves the candidate is compared.
- Unprefixed names are searched across all loaded catalogues, but only among
  entries with the same spelling (exact first, then ASCII-folded same-spelling
  entries) — never by nearest index or nearest name. Every match is compared.
- Placeholders are skipped before any catalogue lookup.
- The owning catalogue recorded in an accepted finding and in `ScopedRef` is the
  catalogue of the winning candidate. When several candidates have the same
  smallest `max |dn|`, the earliest loaded catalogue wins and the finding says
  so.

## 3. Vendor Prefixes and Dispersion Check

Vendor prefixes and their ordered catalogue scopes:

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
material's refractive index with the candidate over the **comparison span**:

- Base span: **400–1000 nm**, sampled on a 10 nm grid, including the upper
  endpoint when it is not on the grid and the helium d line (`587.5618 nm`) when
  it lies inside the span.
- The base span is clipped to the source material's declared validity band (or
  taken from the candidate/source as declared); a source with no declared band
  is checked over full 400–1000 nm.
- An overlap shorter than one 10 nm step (the grid spacing) is not enough to
  verify dispersion; the attempt is rejected with the validity overlap named.

Two bases are compared for every candidate:

- `raw`: the source model's index as returned.
- `air-scaled`: source index divided by the dry-air index from
  `taffeta_materials::air` at the glass reference environment (20 °C,
  101 325 Pa) at each wavelength.

The smaller of the two `max |dn|` values is the candidate's result and its
`basis`; the recorded metric is the maximum absolute index difference in that
basis. Acceptance requires:

- both curves are finite at every sample;
- the comparison span has at least one 10 nm step; and
- `max |dn| < 2.0e-5` (strict inequality; `DISPERSION_TOLERANCE = 2.0e-5`).

Among all exact-name candidates, the smallest `max |dn|` wins (ties keep the
earliest loaded catalogue). Findings use the prefixes `glass mapping accepted:`
or `glass mapping rejected:` and record the source identifier, target entry,
catalogue, `max |dn|`, span, basis, and candidate/selection reason; a rejection
keeps the source material under its original name (the exporter therefore
writes it inline). There is no nearest-index fallback.

Inputs to the current corpus produce:

| Result | Occurrences | Distinct source IDs | Notes |
|---|---:|---:|---|
| Accepted | 1,968 | 496 | `max |dn|` max `1.858e-5` (`N-BK7` -> `presets`, raw); median `0`, 1,821 exact-zero comparisons; 1,962 raw + 6 air-scaled |
| Rejected | 39 | 18 | 30 dispersion mismatches + 8 no-exact-entry + 1 insufficient validity overlap (`LAK10`); mismatch max `1.844e-4` (`H-ZF7LA` raw over 404.813–1000 nm), median `4.8855e-5`; 0 undefined-curve rejections |

Rejected breakdown by basis (dispersion mismatches only): raw 24, air-scaled 6.
The no-exact-entry rejections are the three prefixed IDs `CDGM_D-FK61B-25`,
`CDGM_H-ZF86`, `CDGM_QF71GTI` (8 occurrences across 4 CDGM/+NHG source
projects). `LAK10` is the one validity-overlap rejection.

Accepted mappings by source prefix / target catalogue:

| Source prefix class | Target catalogue | Accepted |
|---|---|---:|
| `HIKARI_` | `NIKON_HIKARI_Opt` | 376 |
| unprefixed | `OHARA_Opt` | 328 |
| `OHARA_` | `OHARA_Opt` | 317 |
| `CDGM_` | `CDGM_Opt` | 223 |
| unprefixed | `Schott_Opt` | 224 |
| `HOYA_` | `HOYA_Opt` | 124 |
| `SCHOTT_` | `Schott_Opt` | 124 |
| `SUMITA_` | `Sumita_Opt` | 75 |
| unprefixed | `presets` | 63 |
| `OHARA_` | `OHARA_OptExt` | 57 |
| unprefixed | `CDGM_Opt` | 53 |
| unprefixed | `HOYA_Opt` | 3 |
| unprefixed | `Sumita_Opt` | 1 |

All 2,007 mapping findings occur in `os-optics-lens` outputs; other parsers use
exact catalogue lookup or source models rather than this mapping path.

### 3.1 Named-glass rechecks

- **N-BK7 (4 previously rejected occurrences, now all accepted).** The
  `lens-efd7c9a51436` fixed-poles Sellmeier model (no `index_reference`) matches
  `presets`/`Schott_Opt` after air scaling: `max |dn| = 9.831e-6` over
  486.266–656.451 nm. The three `POWER_SERIES` F/d/C interpolation models
  (`lens-65d0e603e6f8`, `lens-70d6c1b4c155`, `lens-99d6a7e01246`) match in the
  raw basis: `max |dn| = 1.858e-5` over 486.266–656.451 nm. `presets` wins the
  tie with `Schott_Opt` because both publish identical terms and `presets` is
  loaded first.
- **LAC7 (2 occurrences, accepted).** The fixed-poles Sellmeier source matches
  `HOYA_Opt` after air scaling: `max |dn| = 1.350e-5` over 486.266–656.451 nm.
  Raw differs by `4.691e-4`; over full 400–1000 nm the air-scaled difference is
  `2.144e-4` because the source declares only the visible band.
- **H-LAF3B (6 occurrences, still rejected).** Both loaded exact-name candidates
  are compared: the best is `CDGM_Opt` in the raw basis at `7.310e-5` over
  400–1000 nm; `NHG_Opt` is worse and air scaling moves away from both. The
  source's fitted power series still differs from the current catalogue curve
  beyond the 2e-5 tolerance.
- **LAK10 (1 occurrence, still rejected).** The source is a `CONSTANT_INDEX`
  1.718259547999371 at a single stated wavelength 620.168612 nm with a declared
  band only 619.669–620.669 nm (1.000 nm). Both exact-name candidates
  (`Schott_Opt` and `Sumita_Opt`) are checked; over 400–1000 nm the Schott
  curve differs by `2.733e-2`. There is no dispersion curve to verify, the
  overlap is below one 10 nm comparison step, and the finding records both
  candidates rather than guessing.
- **Other newly accepted air-scaled fixed-poles fits:** `BK10` -> `BK10` in
  `Schott_Opt` (`8.846e-6` over 486.266–656.451 nm), `LAK14` -> `LAK14` in
  `Sumita_Opt` (`1.653e-5`), `SK14` -> `SK14` in `Schott_Opt` (`1.262e-5`).
- **Other residual mismatches (all checked in both baselines and all loaded
  candidates):** `N-SF11` power fit `5.090e-5` raw over 486.266–656.451 nm
  (3 occurrences; `presets`/`Schott_Opt` tie), `N-LASF31A` power fit `2.499e-5`
  raw (3), `H-K51` `2.041e-5` raw, `H-ZF4A` `2.967e-5` raw (5), `H-ZF7LA`
  power fit `1.844e-4` raw over 404.813–1000 nm, `H-ZF10` `4.468e-5` raw,
  `H-ZBAF50` `4.681e-5` raw, `F5` `4.251e-5` air-scaled, `FDS9` `1.543e-4`
  air-scaled, `KZFS4` `3.069e-5` air-scaled, `LAFN21` `2.949e-5` air-scaled,
  `NBFD5` `4.618e-5` air-scaled, and `SF15` `7.997e-5` air-scaled. These are
  inter-line/fit differences above tolerance, not air-basis mismatches.

## 4. Case Classes with Corpus Examples

All examples below come from the generated `literature/lens-designs/format1`
index and documents.

| Case class | Example(s) | Result |
|---|---|---|
| Unprefixed exact catalogue match with matching dispersion | `N-SF2` -> `N-SF2` in `Schott_Opt`; `FCD705` -> `FCD705` in `HOYA_Opt` (`max |dn| = 9.161e-6`); `BK10` -> `BK10` in `Schott_Opt` air-scaled (`8.846e-6`); `LAC7` -> `LAC7` in `HOYA_Opt` air-scaled (`1.350e-5`); `LAK14` -> `LAK14` in `Sumita_Opt` air-scaled (`1.653e-5`); `SK14` -> `SK14` in `Schott_Opt` air-scaled (`1.262e-5`) | Accepted, scoped ref |
| Unprefixed same-spelling candidate with residual dispersion mismatch | `N-SF11` power fit in `presets` (`5.090e-5` raw over 486.266–656.451 nm, 3); `N-LASF31A` (`2.499e-5`, 3); `H-LAF3B` in `CDGM_Opt` (`7.310e-5` raw over 400–1000 nm, 6; `NHG_Opt` also checked); `H-ZF7LA` power fit (`1.844e-4` over 404.813–1000 nm, 4); `H-K51`, `H-ZF4A`, `H-ZF10`, `H-ZBAF50`, `F5`, `FDS9`, `KZFS4`, `LAFN21`, `NBFD5`, `SF15` | Rejected, kept inline under source name |
| Insufficient source validity span | `LAK10` constant index at 620.168612 nm with 1 nm declared band; `Schott_Opt` and `Sumita_Opt` both checked (`2.733e-2` over 400–1000 nm for Schott) | Rejected, kept inline under source name |
| Vendor-prefixed exact vendor match with matching dispersion | `HIKARI_J-FKH1` -> `J-FKH1` in `NIKON_HIKARI_Opt`; `OHARA_S-BSL7` -> `S-BSL7` in `OHARA_Opt`; `CDGM_H-ZK9B` -> `H-ZK9B` in `CDGM_Opt`; `SCHOTT_P-BK7` -> `P-BK7` in `Schott_Opt`; `HOYA_M-TAF1` -> `M-TAF1` in `HOYA_Opt`; `SUMITA_K-LAK14` -> `K-LaK14` in `Sumita_Opt`; `OHARA_S-TIM3` -> `S-TIM3` in `OHARA_OptExt`; `CDGM_H-LAK5A` -> `H-LAK5A` in `CDGM_Opt` | Accepted, scoped ref with fallback |
| Vendor-prefixed name with no exact vendor entry | `CDGM_H-ZF86` -> `H-ZF86`; `CDGM_D-FK61B-25` -> `D-FK61B-25`; `CDGM_QF71GTI` -> `QF71GTI` (8 occurrences across 3 IDs) | Rejected, kept inline under source name |
| Classic name with a loaded classic entry | `BK7` -> `BK7` in `Schott_Opt` (10 accepted os-optics designs after the classic presets were removed, `max |dn| = 0`, selected from the 2 exact-name candidates `Schott_Opt` and `Sumita_Opt`; `presets` is no longer a candidate); `SCHOTT_BK7` -> `BK7` in `Schott_Opt` | Resolves to the exact classic entry, never N-BK7 |
| Classic name without its own catalogue entry | ZMX `SK16` against a catalogue holding only `N-SK16` (including the presets) | Refused if no hints; modelled as `SK16` from hints if present; never borrows `N-SK16` |
| Placeholder with valid hints | `___BLANK 1 0 1.75520 27.53` in `Panasonic Lumix S Pro 70-200mm F4 OIS.zmx`; `___BLANK 1 0 1.5168 64.2`; repeated `___BLANK` records with distinct hints (`6744570a.zmx`) | Modelled under `___BLANK`; distinct hints are distinct models |
| Placeholder with no usable index | `___BLANK 1 0 1.00000 0.00` (Panasonic surface 20); `___BLANK 1 0 1.0000 0` (Ricoh smc Pentax 17mm F4 Fish-Eye surface 11); `___BLANK 1 0 -1 0` (Zeiss Mirotar f4.5 500mm surface 6) | Treated as air, reported as ignored data; never mapped |
| Placeholder with decimal-comma hint | `___BLANK 1 0 1,5168 64.2` in `Yongnuo YN40mm F2.8N.zmx` surface 12 | Hint parsed as `1.5168`, modelled under `___BLANK` |
| `M-*` / `MODEL_*` / `glass(...)` source placeholders | e.g. `M-1.50000-50.00`, `MODEL_F2`, `glass(nd=1.620040,Vd=36.37)` in unit tests and corpus outputs | Never mapped; remain inline with source name |
| Synthetic/source-only named glasses | `SIG-1.43700-95.10`, `P01`, `COC`, `Untitled`, `S-LAL18N`, `CAF2`, `LZ_TK14`, ... (2,995 slots, 421 distinct names in the current run) | Remain inline; no catalogue entry is invented |
| `.optc` generic water names | `Common/Water` (`Sphere.optc`) and `Materials/water` (`Capsule.optc`) | Loaded from source `OpticsDatabase/Materials/Common/Water.mtrl`; scoped refs in `OpticsDatabase` |
| `.optc` generic crown name | `Common/Crown` (`Biconcave.optc`, `Biconvex.optc`, `Negative Meniscus.optc`, `Plano Concave.optc`, `Plano Convex.optc`, `Positive Meniscus.optc`) | Refused as unknown glass (6 failures): source contains no definition |

## 5. Classic-vs-N Table

| Glass name | Kind | Definition / behaviour in presets | Never redirected to |
|---|---|---|---|
| `N-BK7` | N successor | `N-BK7` entry with `SellmeierN::bk7()`, valid 300–2500 nm. Coefficient sources: SCHOTT "Optical Glass Datasheets" 2025 collection, `schott-optical-glass-datasheet-collection-en_2025.pdf` (N-BK7 sheet dated 01-Dec-2023, `https://media.schott.com/api/public/content/38cbbe876d324e03b1881d33f3d26635`), and CC0 1.0 refractiveindex.info entry `specs/schott/optical/N-BK7.yml` (`https://refractiveindex.info/database/data/specs/schott/optical/N-BK7.yml`, formula 2, 0.3–2.5 µm). Coefficients: B1 1.03961212, C1 0.00600069867, B2 0.231792344, C2 0.0200179144, B3 1.01046945, C3 103.560653; identical to the CC0 entry and to the Schott sheet at its printed precision (sheet prints C1 as 0.006000699). | `BK7` |
| `BK7` | Classic — not a preset | No preset entry (the duplicate classic preset was removed). A source `BK7` resolves only to an exact-name loaded catalogue entry (for example the classic `BK7` record in `Schott_Opt`/AGF, whose Sellmeier terms match the N-BK7 fit and the CC0 entry) or is modelled from source hints under `BK7`; without hints it is refused. | `N-BK7` (never an alias) |
| `N-SK16` | N successor | `N-SK16` entry with `SellmeierN::n_sk16()`, valid 310–2500 nm. Coefficient sources: SCHOTT "Optical Glass Datasheets" 2025 collection, `schott-optical-glass-datasheet-collection-en_2025.pdf` (N-SK16 sheet dated 01-Feb-2014, `https://media.schott.com/api/public/content/38cbbe876d324e03b1881d33f3d26635`), and CC0 1.0 refractiveindex.info entry `specs/schott/optical/N-SK16.yml` (`https://refractiveindex.info/database/data/specs/schott/optical/N-SK16.yml`, formula 2, 0.31–2.5 µm). Coefficients: B1 1.34317774, C1 0.00704687339, B2 0.241144399, C2 0.0229005, B3 0.994317969, C3 92.7508526; identical to the CC0 entry and to the Schott sheet at its printed precision (sheet prints C1 as 0.007046873). | `SK16` |
| `SK16` | Classic — not a preset | No preset entry (the duplicate classic preset was removed). The published Cooke triplet's SK16 crown is modelled with the current `N-SK16` preset; a source `SK16` itself resolves only to an exact-name loaded catalogue entry (e.g. a loaded AGF classic record or `Sumita_Opt`) or is modelled from source hints under `SK16`; without hints it is refused. | `N-SK16` (never an alias) |
| `F2` | Classic — genuine fit | `F2` entry with `SellmeierN::f2()` (`n_d` 1.62004, `V_d` 36.37, lead-containing classic F2), distinct from `N-F2` (`n_d` 1.62005, `V_d` 36.43). Coefficients from the CC0 1.0 refractiveindex.info entry `specs/schott/optical/F2.yml` (`https://refractiveindex.info/database/data/specs/schott/optical/F2.yml`, formula 2, 0.32–2.5 µm): B1 1.34533359, C1 0.00997743871, B2 0.209073176, C2 0.0470450767, B3 0.937357162, C3 111.886764; identical to the Schott April 2024 AGF classic F2 record. | `N-F2` |
| `SiO2` | True synonym | Explicit alias sharing the `fused silica` material (`Arc` pointer identity) | Not a family shortcut |

Audit points:

- `crates/taffeta-materials/src/presets.rs` no longer contains `BK7` or `SK16`
  entries at all: both were exact duplicates of the N fits and were removed.
  The library keeps `N-BK7`, `N-SK16`, classic `F2`, fused silica (`SiO2`
  synonym), N-SF11, N-SF5, S-LAM3, S-BAH11, S-FPL53, air, vacuum and diamond.
  The `N-BK7`/`N-SK16` comments cite the SCHOTT 2025 datasheet collection and
  the CC0 refractiveindex.info entries, with the published coefficients
  verified against both.
- `SellmeierN::f2()` is documented as the genuine classic F2 fit, distinct
  from N-F2, and cites the CC0 `specs/schott/optical/F2.yml` entry; its
  coefficients match the classic Schott AGF F2 record and the current fit
  exactly. `n_sk16()` documents that classic `SK16` is not a preset and is
  never redirected to `N-SK16`.
- Default lookup is exact spelling first, then ASCII case folded; classic
  spellings are looked up as themselves. Explicit aliases are only true
  synonyms, and `locate()` prefers the material's own name when emitting a
  scoped reference.
- The ZMX importer test suite covers case-insensitive `N-BK7` lookup, the
  absence of classic `BK7`/`SK16` from the presets (classic `BK7` without hints
  is refused), a loaded classic exact entry winning, refusal when only the N
  successor is loaded, and modelling under the classic name from hints. The
  external OpticsLab `.zmx` fixtures that literally write `GLAS SK16` import
  through a test-local exact classic `SK16` fit, never through an alias of
  `N-SK16`.

## 6. Changes, Presets Audit, and Sourced `.optc` Materials

Code changes in the follow-up:

- `crates/taffeta-literature/src/mapping.rs`: evaluates every exact-name
  candidate across loaded catalogues/vendor scopes instead of only one; compares
  both raw and air-scaled source dispersion; clips the comparison span to the
  source's declared validity and requires at least one 10 nm step; records basis,
  span, candidate count and tie/selection reason in findings.
- `crates/taffeta-literature/src/source.rs`: attaches declared validity bands to
  os-optics `SELLMEIER`, `POWER_SERIES` and `CONSTANT_INDEX` materials (with a
  validity wrapper for constant materials) instead of discarding them.
- `crates/taffeta-literature/src/glass.rs`: recursively loads
  `OpticsDatabase/Materials/**/*.mtrl` through the refractiveindex reader into
  the `OpticsDatabase` scope under source-relative names
  (`Common/Water.mtrl` -> `Common/Water`), and registers the documented legacy
  `Materials/water` alias from the same source file. It reports file/material/
  alias/skipped counts in the index catalog block.
- `crates/taffeta-materials/src/refindex.rs`: accepts the `.mtrl` `range` key as
  an alias for `wavelength_range`.
- `crates/taffeta-materials/src/presets.rs`: removes the duplicate classic `BK7`
  and `SK16` preset entries and keeps only `N-BK7`, `N-SK16` and the rest
  (including classic `F2`). The `N-BK7`/`N-SK16` comments cite the SCHOTT 2025
  datasheet collection and the CC0 refractiveindex.info entries, with the
  published coefficients verified identical at published precision.
- `crates/taffeta-materials/src/dispersion.rs`: `SellmeierN::f2()` is cited to
  the CC0 1.0 refractiveindex.info `specs/schott/optical/F2.yml` entry
  (`formula 2`, `0.32–2.5 µm`) and verified identical to the classic Schott
  April 2024 AGF F2 record (`n_d = 1.62004`, `V_d = 36.37`, `B₁ =
  1.34533359`); classic F2 is a genuine fit distinct from N-F2 (`n_d =
  1.62005`, `V_d = 36.43`). `n_sk16()` documents that classic `SK16` is not a
  preset and is never redirected to `N-SK16`.
- `crates/taffeta-seq/src/presets.rs`, `crates/taffeta-seq` tests/`common`,
  `crates/taffeta/src/catalogue.rs`, `crates/taffeta/src/lenses.rs`,
  `crates/taffeta/tests/import.rs`, `viewer/taffeta-view/src/presets.rs` and the
  Python suite now name `N-SK16` explicitly for the published Cooke triplet's
  SK16 crown (including comments/provenance and the `n-sk16` row glass); the
  pinned d-line constant and d-line catalogue override also key on `N-SK16`.
  External OpticsLab fixtures that literally contain `GLAS SK16` still import
  through an explicit test-local classic `SK16` entry, never an alias.
- Tests added/updated: mapping unit tests for air-scaled matching, validity
  clipping, narrow-validity refusal, all-catalogue candidate comparison and tie
  keeping earliest catalogue; real-corpus source-water `.optc` and Crown refusal
  test; declared-validity retention test; source water `.mtrl` citation test;
  `.mtrl` `range` parser test; material-library absence tests for classic `BK7`
  and `SK16`.
- Conversion rerun after removal (same debug profile as the baseline corpus):
  all totals and statuses are unchanged (4,480 converted, 63 failed, 13
  skipped, 4,509 output sets). Resolution changed for **40 medium slots across
  10 designs**: every one is an os-optics `BK7` scoped reference moving from
  catalogue `presets` to `Schott_Opt` (same `ref = "BK7"`, same `nd`/`Vd`
  fallback; 20 component documents × 2 slots). No other medium name or scope
  changed. In addition, two `OpticsDatabase` ZMX warning records no longer list
  `presets` among the ambiguous `BK7` candidates (warning-only; 12 index design
  records differ in total). There were no `presets`-scoped `SK16` slots in the
  baseline. Mapping split stays 1,968 accepted / 39 rejected; accepted targets
  move `presets` 73 -> 63 and `Schott_Opt` 338 -> 348.

Presets audit result: `presets()` holds `N-BK7`, `N-SK16`, `F2` and the other
built-ins; it holds no classic `BK7` or `SK16` entry at all, and no alias
shortcuts. `F2` is the genuine classic Schott fit, distinct from `N-F2`;
`SiO2` remains only as the fused-silica synonym. Classic `BK7`/`SK16` resolve
only from an exact loaded catalogue entry or are modelled under the classic
name; they are never aliases of the N presets.

### 6.1 Source water citation and Crown refusal

`literature/lens-designs/sources/OpticsDatabase/Materials/Common/Water.mtrl`
(CC0 1.0 refractiveindex.info data) cites:

> M. Daimon and A. Masumura. Measurement of the refractive index of distilled
> water from the near-infrared region to the ultraviolet region, *Appl. Opt.*
> **46**, 3811–3820 (2007), doi:10.1364/AO.46.003811.

It states `formula 2`, range `0.182 1.129` µm (182–1129 nm), and HPLC distilled
water at 20.0 °C, with absolute index at vacuum wavelengths. The loader checks
the parsed `n_d` (`~1.3334`) and validity in `taffeta-materials/tests/database.rs`.
`Common/Water` and `Materials/water` resolve to scoped entries in
`OpticsDatabase`; `Capsule.optc` and `Sphere.optc` convert, while all six
`Common/Crown` `.optc` files still fail with `unknown glass Common/Crown`
because the source has no Crown definition.

## 7. Before/After Stats and Top-20 Unresolved Inline Glasses

Sections 7.1–7.3 preserve the earlier follow-up snapshot; §7.5 records the
current Phase 7 + preset-removal run and the exact resolution impact of
removing the duplicate classic presets.

### 7.1 Conversion totals

Baseline is the post-Task-2/pre-Task-3 generated snapshot; Task 3 is the
previous committed run; Follow-up is the previous follow-up snapshot with
sourced water, cited classic presets and the updated mapping.

| Metric | Before Task 3 | After Task 3 | After Follow-up | Follow-up change |
|---|---:|---:|---:|---:|
| Total design entries | 4,556 | 4,556 | 4,556 | 0 |
| Converted designs | 4,440 | 4,432 | 4,434 | +2 |
| Failed designs | 103 | 111 | 109 | -2 |
| Skipped designs | 13 | 13 | 13 | 0 |
| Written output sets | 4,469 | 4,461 | 4,463 | +2 |
| Component outputs | 178 | 170 | 172 | +2 |
| Assembly outputs | 4,291 | 4,291 | 4,291 | 0 |
| Multi-variant converted designs | 23 | 23 | 23 | 0 |
| Extra outputs from variants | 29 | 29 | 29 | 0 |
| Generator matches | 8 (`Singlet` only) | 0 | 1 (`Singlet`) | +1 |
| AGF glasses loaded | 3,063 / 8 files | 3,063 / 8 files | 3,063 / 8 files | 0 |
| `.mtrl` files loaded | 0 | 0 | 1,805 files / 1,806 entries (1 alias) | +1,805 files |
| `.abbe` material-map glasses | 4 | 4 | 4 | 0 |
| `lensed/core/glass.js` new names | 0 | 0 | 0 | 0 |

The two additional converted designs are `OpticsDatabase/Optics/Simple/Capsule.optc`
and `Sphere.optc`, restored from the sourced water `.mtrl` after Task 3 had
refused all eight `.optc` generic material names. The six remaining `.optc`
refusals are all `Common/Crown`, which has no source definition.
The `.mtrl` loader parsed all 1,805 source files with zero skipped; 1,805
entries plus the documented `Materials/water` alias make 1,806 entries.

Medium-slot breakdown (top-level component `medium` plus non-null `medium_after`
on surfaces, across all 41,980 component documents in the follow-up run):

| Medium slot class | Before | After Task 3 | After Follow-up | Follow-up change |
|---|---:|---:|---:|---:|
| Total medium slots | 91,397 | 91,380 | 91,384 | +4 |
| Catalogue-resolved (`Ref` -> `ScopedRef`) | 5,449 `Ref` (591 distinct) | 8,557 `ScopedRef` (857 distinct) | 8,583 `ScopedRef` (860 distinct) | +26 |
| Inline total | 85,948 | 82,823 | 82,801 | -22 |
| `M-*` inline | 34,608 | 34,608 | 34,608 | 0 |
| `___BLANK` inline | 21,440 | 21,436 | 21,436 | 0 |
| `MODEL_*` inline | 16,258 | 16,258 | 16,258 | 0 |
| Named unresolved inline | 6,137 (818 distinct) | 3,017 (426 distinct) | 2,995 (421 distinct) | -22 |
| Vacuum inline | 4,334 | 4,337 | 4,337 | 0 |
| `glass(nd,Vd)` inline | 3,171 | 3,167 | 3,167 | 0 |

After-scoped references by catalogue: `Schott_Opt` 2,732, `OHARA_Opt` 1,411,
`NIKON_HIKARI_Opt` 1,286, `Sumita_Opt` 930, `CDGM_Opt` 801, `HOYA_Opt` 662,
`OHARA_OptExt` 395, `presets` 218, `NHG_Opt` 144, `OpticsDatabase` 4 (the two
water designs).

### 7.2 Mapping and findings

- Mapping findings: 1,968 accepted + 39 rejected = 2,007.
- Total output findings: 6,185 -> 8,185 (Task 3) -> 8,185 (follow-up; the
  accepted/rejected split moved from 1,959/48 to 1,968/39).
- Output `warning_count` sum: 103,470 -> 114,610 (unchanged from Task 3; the
  two restored `.optc` outputs carry no warnings); outputs with at least one
  warning 1,422; outputs whose stored 40-warning list is truncated 1,233.

Final findings by category:

| Finding category | After Follow-up |
|---|---:|
| Stop role represented by aperture + `meta.stop` | 4,325 |
| Trailing image plane dropped | 1,404 |
| Source coatings omitted | 217 |
| Air-spaced plane kept as standalone component | 179 |
| Vendor mapping accepted | 1,968 |
| Vendor mapping rejected | 39 |
| Missing ZMX object row restored | 24 |
| Missing ZMX wavelength defaulted to d-line | 17 |
| ZMX field points dropped on object-row repair | 7 |
| Other (final glass-closing plane 1 + object in `___BLANK` 4) | 5 |

### 7.3 Top-20 unresolved inline glasses

Counted by inline medium-slot occurrences across all component documents; 421
distinct named unresolved glasses remain (2,995 slots).

| Rank | Inline glass name | Slots |
|---:|---|---:|
| 1 | `SIG-1.43700-95.10` | 119 |
| 2 | `P01` | 84 |
| 3 | `SIG-1.85451-25.15` | 78 |
| 4 | `P02` | 67 |
| 5 | `SIG-1.49700-81.61` | 58 |
| 6 | `P03` | 44 |
| 7 | `SIG-1.85135-40.10` | 44 |
| 8 | `P09` | 41 |
| 9 | `COC` | 40 |
| 10 | `P06` | 40 |
| 11 | `SIG-1.98612-16.48` | 40 |
| 12 | `SIG-1.77047-29.74` | 38 |
| 13 | `SIG-1.80610-40.73` | 38 |
| 14 | `SIG-2.00100-29.13` | 38 |
| 15 | `P04` | 37 |
| 16 | `P05` | 37 |
| 17 | `P08` | 37 |
| 18 | `Untitled` | 36 |
| 19 | `P07` | 35 |
| 20 | `S-LAL18N` | 35 |

### 7.4 EVENASPH before/after parity

The 401 output records across 394 designs whose old findings carried
`ZMX EVENASPH surface(s): PARM 1..8 carried as the r^2..r^16 coefficients`
were compared between the old patched converter at `9666f9f` and the
upstream-fix commit `ab55978`:

| Comparison | Output records | Files byte-identical | Geometry changed | Changed outputs |
|---|---:|---:|---:|---|
| old patched `9666f9f` vs upstream fix `ab55978` | 401 | 401/401 (every file, including all geometry) | 0 | none |
| old patched `9666f9f` vs current follow-up | 401 | 0 full-metadata identical; 400/401 geometry-identical | 1 | `OpticsDatabase:Optics/Photography/Panasonic/Panasonic Lumix/Panasonic Lumix S Pro 70-200mm F4 OIS.zmx` (`OpticsDatabase/Panasonic_Lumix_S_Pro_70-200mm_F4_OIS_5740e7409154f625/`) |

All 401 previously EVENASPH-patched output records are numerically identical
before and after the upstream EVENASPH fix: every output file is byte-identical
between `9666f9f` and `ab55978`, with zero changed outputs or geometries. The
only geometry change seen when comparing those 401 outputs against the current
follow-up tree is the Panasonic file above; it is caused by Task 3's
repeated-`___BLANK` cache and air-placeholder handling, not by EVENASPH
coefficient ordering or unit scaling. All other 400 outputs remain
geometry-identical to the old snapshot; intervening export metadata changes
account for full-file differences.

### 7.5 Preset-removal resolution impact (current run)

Current conversion after removing the duplicate classic presets (Phase 7 Part A
baseline, same debug profile): **4,480 converted, 63 failed, 13 skipped,
4,509 output sets** (172 component outputs, 4,337 assembly outputs); all
catalogue counts are unchanged (8 AGF files / 3,063 glasses / 1 skipped; 1,805
`.mtrl` files / 1,806 entries / 1 alias; 4 `.abbe` glasses; 0 lensed fallback).
The current medium-slot scan over 42,734 component documents (42,562
`*.component.json` plus 172 single-component `component.json`) is **92,966
slots**: 9,234 scoped references and 83,732 inline (4,052 `glass(nd,Vd)`,
34,608 `M-*`, 21,436 `___BLANK`, 16,258 `MODEL_*`, 2,995 named unresolved
across 421 distinct names, and 4,383 vacuum). Scoped references by catalogue:
`Schott_Opt` 3,235, `OHARA_Opt` 1,411, `NIKON_HIKARI_Opt` 1,286, `Sumita_Opt`
940, `CDGM_Opt` 827, `HOYA_Opt` 664, `OHARA_OptExt` 532, `presets` 178,
`NHG_Opt` 157, `OpticsDatabase` 4 (the two sourced-water components). Before
the preset removal the same scan gave `Schott_Opt` 3,195 and `presets` 218,
with all other counts identical.

Resolution changed because of the preset removal:

- **40 medium slots across 10 os-optics-lens designs** (20 component documents,
  each with its top-level `medium` and one surface `medium_after`) changed
  catalogue scope: every one is `ref = "BK7"` moving from `catalogue =
  "presets"` to `catalogue = "Schott_Opt"`, with identical `nd`/`Vd` fallback
  (`BK7` classic fit). No other medium reference changed its name or catalogue,
  no inline/scoped class changed, and no converted/failed/skipped status or
  output count changed.
- Mapping findings stay **1,968 accepted / 39 rejected**. Ten accepted
  `BK7` -> `BK7` findings (from the 10 designs above) retarget from `presets` to
  `Schott_Opt`; accepted target totals move from `presets` 73 / `Schott_Opt`
  338 to `presets` 63 / `Schott_Opt` 348.
- Two additional `OpticsDatabase` ZMX outputs (`Telescope Fraunhofer.zmx`,
  `Telescope Gauss.zmx`) changed only their ambiguous-glass warning text: the
  `presets` `BK7` candidate is gone and `Sumita_Opt` + `Schott_Opt` remain.
  Including those warning-only records, 12 index design records differ from
  the Phase 7 baseline; **10 designs / 40 slots** changed actual resolution.
- The baseline had **no `presets`-scoped `SK16` slots**, so removal changed no
  SK16 medium resolution in the current corpus (classic source `SK16` already
  resolved to exact loaded entries such as Sumita's `SK16` under the existing
  mapping policy).

## 8. Open Issues and Extension

- **Remaining unresolved inline names.** 2,995 named slots (421 distinct names)
  still have no catalogue entry and are exported inline. They include synthetic
  source names (`SIG-...`, `P01`-`P09`), opaque names (`Untitled`, `COC`), and
  catalogue-style names absent from the loaded local catalogues (`S-LAL18N`,
  `CAF2`, `LZ_TK14`, `G188815`, ...). A future catalogue expansion or explicit
  source-specific vendor scope could resolve some of them.
- **Residual rejected dispersion-checked IDs.** 18 distinct source identifiers
  remain rejected: 14 residual dispersion mismatches (`F5`, `FDS9`, `H-K51`,
  `H-LAF3B`, `H-ZBAF50`, `H-ZF10`, `H-ZF4A`, `H-ZF7LA`, `KZFS4`, `LAFN21`,
  `N-LASF31A`, `N-SF11`, `NBFD5`, `SF15`), three missing prefixed exact entries
  (`CDGM_D-FK61B-25`, `CDGM_H-ZF86`, `CDGM_QF71GTI`), and `LAK10` (constant-index
  source, 1 nm declared validity). They remain under their source names by
  design; resolving the mismatches requires an authoritative matching source
  curve/melt data, not a nearest-index fit or a wider tolerance.
- **`Common/Crown` still has no source data.** Six `.optc` designs fail on it.
  The source tree's only Common `.mtrl` is `Water.mtrl`; no Crown `n_d`/`V_d` or
  dispersion definition exists in `Materials`, the `.abbe` maps, or the path
  map. Inventing one would reverse the no-hidden-guesses policy.
- **Scope of vendor mapping.** The dispersion-checked mapping currently runs in
  the os-optics-lens parser. Other formats use exact catalogue lookup (ZMX
  import, `.optc`, LensLibrary, lensed) or source models; extending the mapping
  helper to a future parser should reuse `mapping.rs` and its placeholder,
  validity-span, raw/air-scaled and scope rules rather than adding
  format-specific hardcodes. The `.mtrl` loader is source-specific to the
  `OpticsDatabase` material tree; its `Materials/water` alias is explicitly
  documented.
- **Classic entries in external catalogues.** The built-in presets contain no
  classic `BK7` or `SK16` entries at all (they ship only `N-BK7`, `N-SK16` and
  classic `F2`; the former classic duplicates were removed). The local Schott
  AGF loaded at runtime has its own classic entries with matching published
  terms (e.g. classic `BK7` in `Schott_Opt`, chosen for 10 corpus designs once
  the presets no longer supply one). Future AGF/catalogue loaders must preserve
  classic and N records as distinct entries, keep source `BK7`/`SK16` resolving
  only to exact-name loaded entries or source models, and avoid reintroducing
  aliases or duplicate presets at load time.
- **Format 1 medium coverage.** Scoped references with fallback are emitted for
  all catalogue-resolved media (including the sourced water entries in
  `OpticsDatabase`), but `ScopedRef` does not validate that a downstream
  consumer honours the requested catalogue if multiple catalogues register the
  same name. The exporter records the catalogue, and validation of
  cross-catalogue resolution remains a consumer/format-v1-v2 question.
- **Placeholder semantics.** `___BLANK` with no index above 1 is treated as
  air; this matches the observed Zemax corpus but is a convention. Other
  placeholder names (`M-*`, `MODEL_*`, `glass(...)`) remain opaque source
  models and are never mapped.
