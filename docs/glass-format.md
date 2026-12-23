# Taffeta glass files

One JSON file per glass, one folder per vendor:

```text
<root>/schott/N-BK7.json
<root>/ohara/S-FPL53.json
<root>/index.json          counts per vendor and conversion findings
```

- **Format and loader:** `taffeta_materials::glass_record` (`GlassRecord`, `load_glass`, `load_glass_dir`)
- **Catalogues:** `crates/taffeta-materials/data/glass`, about 2,970 glasses of Schott,
  Ohara, HOYA, CDGM, NHG, Hikari and Sumita, and 64 other glasses (below)
- **Converter:** `crates/taffeta-glasscat`

Plastics, crystals, fused silica, adhesives and liquids have their own files, see
[material-format.md](material-format.md).

This is Taffeta's only glass definition. The presets are compiled from these
files, and the AGF reader (`taffeta_materials::agf`) returns the same
`GlassRecord`.

## Converting

```text
cargo run -p taffeta-glasscat -- --out crates/taffeta-materials/data/glass \
    schott-overview.xlsx ohara.xlsx CDGM202609.xlsx Optical-Glass-Date.xlsx \
    OHARA_261118.AGF Schott_Opt.AGF HOYA20260707.agf HOYA_Opt.agf ...
```

Workbooks of Schott, Ohara, HOYA, CDGM, NHG, Hikari and Sumita are recognised by
their column titles. Hidden sheets, sheets without a glass table and unknown
columns are skipped and listed in `index.json`.

The vendor of an AGF file comes from its name, or from `VENDOR=FILE`. Give the
newest AGF of a vendor first: later ones only add glasses it does not have.

The vendors' own files are not in the repository. They state no licence for
redistribution; the converted values are included by the owner's decision, see
`NOTICE.md`. Do not edit the JSON files by hand: convert again.

## Glasses that do not come from the converter

- **`lzos`**, 53 glasses of the Russian maker LZOS, for older lenses. 51 are
  formulas that Taffeta fitted to the maker's indices in the refractiveindex.info
  database; `remarks` gives the fit error and any index that was not used.
  `LZ_BF7` and `LZ_K100` are the formulas of an old Zemax catalogue.
- **`H-QK3` and `H-LAF50A`** in `cdgm`, which CDGM no longer lists. They are not
  aliases of `H-QK3L` and `H-LAF50B`: the formulas differ.
- **`corning`**, eight glasses that old photographic lenses use (`D28-28`, `C90-55`,
  …), and **`irphotonics`**, the fluoride glass `UVIR`. Both are old Zemax
  catalogues read by the converter; the makers no longer offer them.

LZOS names keep Zemax's prefix, `LZ_TK14` for TK14. Many of the maker's names are
also names of other glasses (F8, LF7, TF3), and a lookup without a vendor would
return the wrong one. The converter does not write these glasses, and
`index.json` does not count them.

## Loading

```rust
let glasses = taffeta_materials::load_glass_dir(Path::new("crates/taffeta-materials/data/glass"))?;
let bk7 = glasses.library.resolve("N-BK7", &["SCHOTT"]);
```

The vendor name is the catalogue scope. A material has the dispersion formula,
its declared range, and Schott's thermal model if all six constants are given.
A glass without a formula has no material and is listed in `skipped`; its index
is not guessed from `n_d` and `V_d`.

## Rules

- **Units are in the field names.** Wavelengths are nm; only the dispersion
  coefficients and `λ_TK` are in µm, as published.
- **Absent means not published.** Fillers in the sources (`-1`, `_`, `-`, `#N/A`,
  all-zero `TD` lines, `n_d = 1` on infrared glasses) are left out.
- **Priority:** workbook, then the vendor's first AGF file. Values of a later AGF
  are not used for a glass that is already known.
- **Same glass:** names must be equal, or equal without case and blanks. The first
  AGF's spelling becomes `name`, the other one goes to `aliases`.
- **Agreement:** two values agree if they are equal to the digits of the coarser
  one. The finer value is kept. Class `4c` agrees with 4 and `3*` with 3. A
  workbook's melt-frequency letter replaces the AGF's number code.
- **Disagreement** is recorded in `conflicts` with both values. Nothing is
  averaged or dropped silently.
- **File names** replace anything but ASCII letters, digits and `-+.()_` with
  `_`. `name` inside the file is the real name: `H-K9L*` is in `H-K9L_.json`.

## Fields and their sources

Workbook columns: **S** Schott, **O** Ohara, **Y** HOYA, **C** CDGM, **N** NHG,
**K** Hikari, **M** Sumita. A letter means the vendor's workbook gives the field
for at least some glasses. The AGF column gives the line and slot.

| Section | Field | Zemax AGF | Workbooks |
|---|---|---|---|
| — | `vendor`, `name`, `aliases` | `NM` 1 | all |
| `codes` | `glass_code` | `NM` 3 | all |
| | `glass_code_e` | | O K |
| `availability` | `status`, `exclude_from_substitution` | `NM` 7, 6 | |
| | `melt_frequency` | `NM` 8 | C N K M |
| | `relative_price` | `OD` 1 | S C N |
| | `recommendation` | | Y N |
| | `production_method` | | N |
| | `similar_glasses` (other vendors' glasses) | | Y N K |
| | `remarks` | `GC` | S O Y C N M |
| | `lists` (sheet names) | | S O C N |
| | `revised` | | S Y N K |
| | `becomes_inquiry` | | S |
| `optical` | `n_d`, `v_d` | `NM` 4, 5 | all |
| | `n_e`, `v_e`, principal dispersions | | all |
| | `formula_range_nm` | `LD` | |
| | `indices` | | all |
| | `partial_dispersions` | | O Y C N K M |
| | `relative_partial_dispersions`, `…_e` | | all |
| | `partial_dispersion_deviations` | `ED` 4 (`g,F`) | all |
| | `infrared_abbe_numbers` | | C N |
| | `dielectric_constant` | | N |
| `dispersion` | `formula`, `coefficients` | `NM` 2, `CD` | all |
| | `fit_error_visible`, `fit_error_infrared` | | K |
| `dispersion_alternatives` | a second fit | | K |
| `thermo_optic` | `d0` … `lambda_tk_um` | `TD` 1–6 | S O Y C N M |
| | `reference_temperature_c` | `TD` 7 | |
| | `dn_dt`, relative to air | | all |
| | `dn_dt`, absolute | | S Y N K M |
| | `dv_dt` | | Y |
| | `annealing_rate_index_change` | | Y N |
| `transmission` | `internal` | `IT` | all |
| | `colour_code` | | S |
| | `lambda_80_nm`, `lambda_70_nm`, `lambda_5_nm` | | all |
| | `internal_lambda_80_nm`, `internal_lambda_5_nm` | | O Y N K |
| | `colour_contribution_bgr` | | O Y K |
| | `chromaticity_xy` | | Y |
| | `solarization_percent` | | N |
| `thermal` | `expansion_1e6_per_k` | `ED` 1, 2 | all |
| | `ignore_expansion` | `ED` 5 | |
| | `transformation_c`, `yield_point_c` | | all |
| | `strain_point_c` | | O Y C N K |
| | `annealing_point_c` | | S O Y C N K |
| | `softening_point_c` | | S O Y C K |
| | `heat_capacity_j_per_g_k` | `MD` 4 | S Y C N K M |
| | `conductivity_w_per_m_k` | `MD` 5 | all |
| | `diffusivity_1e6_m2_per_s` | | K |
| `mechanical` | `density_g_per_cm3` | `ED` 3 | all |
| | `youngs_modulus_gpa`, `poisson_ratio`, `knoop_hardness` | `MD` 1–3 | all |
| | `shear_modulus_gpa` | | O Y C N K M |
| | `knoop_group` | | O Y K M |
| | `vickers_hardness` | | M |
| | `flexural_strength_mpa` | | Y N |
| | `compressive_strength_mpa`, `flexural_modulus_gpa` | | N has the columns, still empty |
| | `grindability_hg` | | S |
| | `abrasion_jogis` | | all |
| | `stress_optical_1e6_per_mpa` | `BD` 2 | S O Y C N K |
| | `stress_optical_wavelength_nm`, `…_components_…` | `BD` 1, 3–4 | |
| `chemical` | `climatic_cr` | `OD` 2 | all |
| | `climatic_cr_min` | | O |
| | `stain_fr` | `OD` 3 | S Y |
| | `acid_sr` | `OD` 4 | S O |
| | `alkali_ar` | `OD` 5 | S N |
| | `phosphate_pr` | `OD` 6 | S O N K |
| | `water_jogis`, `acid_jogis` | vendor slots, see below | all |
| | `acid_surface` | vendor slots, see below | C N K |
| | `weathering_surface` | | C N |
| | `water_intrinsic`, `latent_scratch_naoh`, `latent_scratch_stpp` | | Y |
| | `bubble_class` | | M |
| | `composition` | | C N (infrared glasses) |

`sources` names each file with the line or row and the edition it states.

## Dispersion formulas

λ in µm. The names follow Zemax; the number is its formula code.

| Name | Code | Equation |
|---|---|---|
| `schott` | 1 | `n² = a0 + a1λ² + a2λ⁻² + a3λ⁻⁴ + a4λ⁻⁶ + a5λ⁻⁸` |
| `sellmeier_1` | 2 | `n² = 1 + Σ Kᵢλ²/(λ² − Lᵢ)`, 3 terms, `K1 L1 K2 L2 K3 L3` |
| `herzberger` | 3 | `n = A + BL + CL² + Dλ² + Eλ⁴ + Fλ⁶`, `L = 1/(λ² − 0.028)` |
| `sellmeier_2` | 4 | `n² = 1 + A + B1λ²/(λ² − λ1²) + B2/(λ² − λ2²)` |
| `conrady` | 5 | `n = n0 + A/λ + B/λ^3.5` |
| `sellmeier_3` | 6 | as `sellmeier_1`, 4 terms |
| `handbook_1` | 7 | `n² = A + B/(λ² − C) − Dλ²` |
| `handbook_2` | 8 | `n² = A + Bλ²/(λ² − C) − Dλ²` |
| `sellmeier_4` | 9 | `n² = A + Bλ²/(λ² − C) + Dλ²/(λ² − E)` |
| `extended` | 10 | `schott` + `a6λ⁻¹⁰ + a7λ⁻¹²` |
| `sellmeier_5` | 11 | as `sellmeier_1`, 5 terms |
| `extended_2` | 12 | `schott` + `a6λ⁴ + a7λ⁶` |
| `extended_3` | 13 | `n² = a0 + a1λ² + a2λ⁴ + a3λ⁻² + a4λ⁻⁴ + … + a8λ⁻¹²` |
| `lorentz_lorenz` | — | `(n² − 1)/(n² + 2) = Σ Pᵢλ²/(λ² − Qᵢ)`, 3 terms, `P1 Q1 P2 Q2 P3 Q3` |

`lorentz_lorenz` is Hikari's second fit and appears only in
`dispersion_alternatives`. The vendor files use 1, 2, 3, 6, 12 and 13. Indices are relative to air at the
reference temperature, as vendors print them.

## Points to know

- **`MD` and `BD` slots** were identified by comparison, not from a
  specification: Schott's AGF and Schott's workbook agree on them for about 150
  glasses. For other vendors the same order is assumed.
- **Expansion ranges of AGF files** are Zemax's nominal ones, −30…70 °C and
  100…300 °C. Exceptions, from the workbooks: 20…300 °C for Schott's second value,
  −50…80 °C for NHG's first. A vendor may use
  another range; Hikari says so in `remarks`.
- **`OD` slots differ by vendor.** They are named after Schott's tests, but HOYA
  puts its water class in slot 2 and its acid class in slot 4 (`water_jogis`,
  `acid_jogis`), Sumita its powder acid class in slot 4 (`acid_jogis`), and NHG
  and CDGM their surface acid class in slot 4 (`acid_surface`). Found by
  comparison with the workbooks.
- **Class scales differ between vendors.** Ohara's `W(S)` and Schott's `CR` are
  different tests in the same Zemax slot. Compare classes within one vendor.
- **`relative_price`** is scaled to the vendor's BK7 equivalent = 1. CDGM's
  workbook and NHG's files print 10 for it.
- **`melt_frequency`** is on each vendor's own scale.
- **`annealing_rate_index_change`** is the number as printed.

## Checks

The converter compares each formula with the printed `n_d` and every printed
line index, and reports a difference above 1.5 units of the last printed digit
(at most five decimals are used) in `index.json`.

`cargo test -p taffeta-glasscat --test catalogue` loads every converted file and
compares the thermal model with the printed absolute dn/dT.
