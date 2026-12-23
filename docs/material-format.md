# Taffeta optical material files

Plastics, crystals, fused silica, adhesives and liquids: one JSON file per material in
`crates/taffeta-materials/data/material/<class>`. Glasses are in `data/glass`
([glass-format.md](glass-format.md)), coating films in `data/film`
([film-format.md](film-format.md)).

| Class | Scope | Files | With dispersion |
|---|---|---:|---:|
| Optical plastics | `plastics` | 49 | 48 |
| Crystals, semiconductors and infrared materials | `crystals` | 48 | 48 |
| Fused silica and fused quartz | `fusedsilica` | 12 | 12 |
| Cements and adhesives, cured | `adhesives` | 82 | 6 |
| Immersion and index-matching liquids | `liquids` | 8 | 7 |

They are built into `taffeta-materials`:

```rust
use taffeta_materials::{optical_material, optical_material_library, optical_materials, presets};

let lens = optical_material("E48R")?;           // a Material
let mut library = presets();                    // for a design:
library.extend(optical_material_library());     // everything with dispersion
for record in optical_materials() {             // sources, ranges, notes
    println!("{}: {:?}", record.name, record.range_nm);
}
```

In Python: `library = taffeta.MaterialLibrary.optical_materials()`.

`load_optical_material` reads a file of your own. A new file in the folder must
also be added to the list in `src/optical_material.rs`, which a test checks.

## Fields

| Field | Meaning |
|---|---|
| `format`, `version` | `"taffeta-material"`, `1` |
| `class` | `plastic`, `crystal`, `fusedsilica`, `adhesive` or `liquid`, equal to the folder |
| `name`, `aliases` | unique over all classes, ignoring case; `name` is the file name |
| `vendor`, `composition` | the maker of a commercial product; what it is |
| `axis` | the ray or principal axis of a birefringent crystal, one file each |
| `range_nm` | the wavelength range of the formula |
| `dispersion` | `model` `zemax` (formulas of the glass files) or `refractiveindex` (formulas 1-9 of refractiveindex.info), `formula`, `coefficients` with the wavelength in µm |
| `n_d`, `v_d` | computed from the formula, where the range covers the F, d and C lines |
| `single_index` | the index the maker prints, `n` and, if stated, `wavelength_nm`; cured, for an adhesive |
| `uncured_index` | the printed index of the liquid adhesive |
| `temperature_c`, `thermo_optic` | temperature of the data; Schott's thermal model, as in the glass files |
| `density_g_per_cm3` | density |
| `source`, `notes` | where the values come from; known limits |

The formulas have no absorption. Many of these materials absorb inside or near
the end of their range.

## Adhesives

- **Only six adhesives have dispersion data.** For the others the maker prints one
  index, mostly to two decimals. `optical_material` then returns an error that
  names this index, and the material is not in the library. If a constant index
  is enough, ask for it with `MaterialRecord::constant_index_material`. For
  comparison, NOA61 changes by 0.019 between 436 and 644 nm.
- **The number of a Norland low-index grade is the index of the liquid.** NOA133
  is 1.33 as a liquid and 1.37 cured. The files give both.
- **Sources disagree by about 0.005** for NOA65, NOA81 and NOA1348; see `notes`.

## Plastics

- The vendor grades (ZEONEX, APEL, OKP, Iupizeta, Panlite, ARTON) come from a
  Zemax-format catalogue. Every formula was checked against the index and Abbe
  number printed there. `PMMA`, `PC` and `PS` are measurements of the generic
  polymer; a commercial grade can differ in the third decimal.
- For 16 vendor grades the published thermal coefficients were left out because
  they give an implausible dn/dT or have a resonance inside the wavelength range.

## Crystals

A birefringent crystal has no entry without a ray: use `sapphire-o` or
`sapphire-e`. For KTP and LBO the axes are `alpha`, `beta` and `gamma`, in
order of increasing index. `quartz` is crystalline; for the glass see below.

## Fused silica

| File | Also found as | n_d | V_d | Range, nm |
|---|---|---:|---:|---|
| `fused-silica` | `fused silica`, `UVFS`, `F_SILICA`, `SILICA` | 1.458464 | 67.82 | 210-3710 |
| `HPFS-7979` | `C7979`, `HPFS-8655`, `C8655` | 1.458527 | 67.81 | 184.95-2326.05 |
| `HPFS-7980` | `C7980` | 1.458467 | 67.80 | 184.95-1128.95 |
| `Infrasil` | `Infrasil-301`, `Infrasil-302`, `Herasil`, `Herasil-102`, `Homosil`, `HOQ` | 1.458563 | 67.67 | 202.54-3500 |
| `Lithosil` | `Lithosil-Q0`, `Lithosil-Q1`, `Lithosil-Q2`, `Lithosil-QT` | 1.458435 | 67.79 | 193-2325.59 |
| `NIFS-A` | `NIFS-S`, `NIFS-U` | 1.458477 | 67.83 | 184.89-2325.42 |
| `NIFS-V` |  | 1.458564 | 67.86 | 184.89-2325.42 |
| `SK-1300` |  | 1.458567 | 67.84 | 365.015-2325.42 |
| `SK-1310` |  | 1.458663 | 67.86 | 365.015-2325.42 |
| `Suprasil` | `Suprasil-1`, `Suprasil-2`, `Suprasil-311`, `Suprasil-312`, `Suprasil-300`, `Suprasil-3001`, `Suprasil-3002`, `Spectrosil`, `Spectrosil-2000` | 1.458464 | 67.88 | 190-3500 |
| `Tosoh-ED-H` |  | 1.458611 | 67.76 | 184.95-1530 |
| `Tosoh-ES` | `Tosoh-ESL-1`, `Tosoh-ESL-1000`, `Tosoh-ESL-2`, `Tosoh-ESL-2000` | 1.458497 | 67.73 | 184.95-1530 |

- `fused-silica` is Malitson's formula, the one to use when the grade is unknown.
- The makers differ by up to 2e-4 in `n_d`. Part of this is the temperature of the
  data, 20 to 25 °C (`temperature_c`), at about 1e-5 per K.
- Makers often give one formula for several grades. The grades then differ in
  absorption, homogeneity and laser resistance, which the files do not describe.
- `Lithosil`, `NIFS-V` and `NIFS-A` follow the temperature; the others have no
  thermal model.
- `SK-1300` and `SK-1310` are also in `data/glass/ohara`, with the same formula.
