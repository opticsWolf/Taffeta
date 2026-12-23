# Taffeta film material files

One JSON file per coating material in `crates/taffeta-materials/data/film`: 29
reference-like dispersion models for oxides, fluorides, sulfides, transparent
conductors and metals, and two published tables, `Ag-table` and `Al-table`. They are built into `taffeta-materials`:

```rust
use taffeta_materials::{film, films};

let tio2 = film("TiO2")?;                       // a Material, for a coating's registry
let registry = MaterialRegistry::new().with(tio2).with(film("SiO2")?);
for record in films() {                         // source, range, fit quality, notes
    println!("{}: {:?} nm", record.name, record.range_nm);
}
```

A film has no index outside its `range_nm`: `nk` gives NaN, and `nk_checked` and
a coating solve report an error. The films are separate from `presets()`, where
`SiO2` is bulk fused silica. `load_film` reads a file of your own; a new file in
the folder must also be added to the list in `src/film.rs`, which a test checks.

If you use the files outside Taffeta: the `UBF` ones need navette 0.13.0 or newer.
Older versions evaluate them without an error message, but n is off by up to 0.03
([Navette issue 8](https://github.com/opticsWolf/Navette/issues/8)).

## Fields

| Field | Meaning |
|---|---|
| `format`, `version` | `"taffeta-film"`, `1` |
| `name` | unique, equal to the file name |
| `formula`, `process` | what the film is and how it was made |
| `form` | `film`, or `bulk` for crystal data that is not meant for coatings |
| `range_nm` | wavelength range of the model, the range of the fit unless `notes` says otherwise; do not use the model outside it |
| `optical` | a navette `MaterialSpec`: `model` and `params`, energies in eV |
| `fit` | `rms_n` and `rms_k` against the source over the whole range, and `quality` |
| `source` | `reference`, `doi`, and where the numbers were taken from |
| `notes` | known limits; read them before using a file |

The rms values include the strongly absorbing ultraviolet. Between 400 and
1100 nm the `good` UBF files are closer, 1e-5 to 5e-4 rms in n (HfO2: 1.3e-3).

## Reading UBF parameters

- They describe the curve, not the material. Different sets give nearly the same
  n and k, so do not take `Eg` as the measured gap.
- Below the gap k falls as exp(gamma E / Eu): the Urbach energy is `Eu / gamma`,
  not `Eu`.
- All fits keep `gamma` below 2, so that the total oscillator strength is finite.

## Choosing a file

- Silver and aluminium come as a fitted model (`Ag`, `Al`) and as a table
  (`Ag-table`, `Al-table`). The tables hold the values `MetalMirror` uses, so
  existing designs keep their numbers; they are interpolated linearly. `Ag` is
  fitted to a newer measurement than `Ag-table` and differs from it.
- Several materials have variants. The plain name is the one for coatings:
  `Y2O3` and `ZrO2`, not `Y2O3-bulk` and `ZrO2-bulk`.
- `ITO` covers 200-987 nm; use `ITO-NIR` above that.
- `HfO2` is extrapolated from 620 to 1100 nm, with about 0.01 uncertainty in n.
  `NdF3` ends at 500 nm.
- `ZnSe` is poor below 550 nm, `NdF3` was read off printed figures, and `NiCr`
  is an unverified published Drude model.
- Real films depend on the process. These are starting points for a design, not
  a replacement for measuring your own films.
