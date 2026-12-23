# Taffeta film material files

One JSON file per coating material in `crates/taffeta-materials/data/film`: 29
reference-like dispersion models for oxides, fluorides, sulfides, transparent
conductors and metals. Nothing in Taffeta loads them yet.

**The files with `"requires": {"navette": ">=0.13.0"}` need that version.** Their
UBF parameters were fitted with the exact Kramers-Kronig transform of navette
0.13.0 ([Navette issue 8](https://github.com/opticsWolf/Navette/issues/8)).
navette 0.12 evaluates them without an error message, but n is off by up to 0.03
over the whole range. A loader must check this field. The other files give the same
values in both versions.

## Fields

| Field | Meaning |
|---|---|
| `format`, `version` | `"taffeta-film"`, `1` |
| `name` | unique, equal to the file name |
| `formula`, `process` | what the film is and how it was made |
| `form` | `film`, or `bulk` for crystal data that is not meant for coatings |
| `range_nm` | wavelength range of the fit; do not use the model outside it |
| `optical` | a navette `MaterialSpec`: `model` and `params`, energies in eV |
| `fit` | `rms_n` and `rms_k` against the source over the whole range, and `quality` |
| `source` | `reference`, `doi`, and where the numbers were taken from |
| `requires` | the navette version needed, when it matters |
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

- Several materials have variants. The plain name is the one for coatings:
  `Y2O3` and `ZrO2`, not `Y2O3-bulk` and `ZrO2-bulk`.
- `ITO` covers 200-987 nm; use `ITO-NIR` above that.
- `ZnSe` is poor below 550 nm, `NdF3` was read off printed figures, and `NiCr`
  is an unverified published Drude model.
- Real films depend on the process. These are starting points for a design, not
  a replacement for measuring your own films.
