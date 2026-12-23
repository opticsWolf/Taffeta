# Taffeta optical material files

Plastics, crystals, adhesives and liquids: one JSON file per material in
`crates/taffeta-materials/data/material/<class>`. Glasses are in `data/glass`
([glass-format.md](glass-format.md)), coating films in `data/film`
([film-format.md](film-format.md)).

| Class | Scope | Files | With dispersion |
|---|---|---:|---:|
| Optical plastics | `plastics` | 48 | 47 |
| Crystals, semiconductors and infrared materials | `crystals` | 48 | 48 |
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
| `class` | `plastic`, `crystal`, `adhesive` or `liquid`, equal to the folder |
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
- For 15 vendor grades the published thermal coefficients were left out because
  they give an implausible dn/dT or have a resonance inside the wavelength range.

## Crystals

A birefringent crystal has no entry without a ray: use `sapphire-o` or
`sapphire-e`. For KTP and LBO the axes are `alpha`, `beta` and `gamma`, in
order of increasing index. `quartz` is crystalline; fused silica is in `presets()`.
