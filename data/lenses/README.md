# Lens catalogue

2,061 lens designs in Taffeta's format, one file per lens. Most are numerical examples from published patents;
159 are catalogue achromats of Edmund Optics.

| Folder | Lenses | |
|---|---:|---|
| `camera` | 1,651 | photographic, cine and phone lenses, primes and zoom positions |
| `achromat` | 159 | catalogue lenses of Edmund Optics, by stock number |
| `eyepiece` | 68 | most are stored with the eye in front: the exit pupil is the first surface |
| `microscope` | 35 | objectives |
| `anamorphic` | 11 | lenses with cylindrical surfaces |
| `machine-vision` | 8 | |
| `projection` | 24 | |
| `endoscope` | 70 | objectives |
| `telescope` | 12 | |
| `spectrometer` | 13 | complete instruments with prisms or gratings; some use ideal lenses |
| `other` | 10 | designs without a clear type |

`index.json` lists every lens with its file, names, patents and their dates, focal length and f-number.

## Loading a lens

A file is a `taffeta.assembly/1` document (see [docs/format-1.md](../../docs/format-1.md)) with its components
embedded, so no other lens file is needed. Glass names refer to Taffeta's own catalogues:

```rust
let mut materials = taffeta_materials::optical_material_library();
materials.extend(taffeta_materials::load_glass_dir("crates/taffeta-materials/data/glass".as_ref())?.library);
let document: taffeta_io::document::AssemblyDocument =
    serde_json::from_str(&std::fs::read_to_string("data/lenses/camera/tessar-1902-50mm.json")?)?;
let lens = taffeta::document::assembly_system(&document, &|_| None, &materials)?;
```

`cargo run --release --example lens_catalogue -- tessar` does this for every lens that matches a word.

## What a file says

The surfaces, spacings, clear apertures and glasses are in `instances`. `meta` adds:

| Field | Meaning |
|---|---|
| `patents`, `example` | patent numbers, and the example if the source names it |
| `patent_dates` | for each patent number, `priority`, `filed` and `published` as far as known: a day, or only the year. A lone year comes from the number itself, from lists of patent numbers per year, or from dated patents with neighbouring numbers. For 15 old German, British, French and Swiss patents only a range is known, written `1957-12-12/1958-01-30`: published on or between these days |
| `published` | for a lens from a book or a paper: the year of that publication |
| `other_names`, `other_patents` | further names of the same lens, and other patents that print the same prescription |
| `efl_mm`, `bfl_mm` | focal length and back focal length at the d line, computed by Taffeta |
| `efl_x_mm`, `efl_y_mm` | the same for a lens with two focal lengths |
| `afocal` | `true` if the lens has no useful focal length |
| `f_number`, `numerical_aperture`, `half_field_deg` | as the source states them |
| `family` | shared by the zoom positions and variants of one design |
| `glass_note` | glasses the source named without giving data |
| `correction` | the source file differed from the patent; says which publication the corrected values come from |
| `source` | collection, id there, and the licence texts in `licenses/` that apply |

## Names

A lens has its product name if one is known, otherwise a description: what it is, focal length, aperture, and
the author and year of the publication. For a zoom lens the name ends with the focal length of the position.

Most product names were matched to their patents by Bill Claff
([PhotonsToPhotos Optical Bench](https://www.photonstophotos.net/)). Only the names are taken from there, no lens
data. The match is his research, not a statement of the maker.

## Glasses

Every glass in the catalogue is certain in one of two ways:

- **By name**: `{"ref": "N-BK7", "catalogue": "SCHOTT"}`. The source names the glass, and its indices at the
  F, d and C lines agree with Taffeta's entry to 0.0005.
- **By numbers**: `{"inline": {"name": "1.51633/64.14", "nd": 1.51633, "vd": 64.14}}`. The source, usually a
  patent, prints only the index and the Abbe number. No glass name is guessed. Between the lines the
  dispersion is a model, so treat secondary colour with care.

Where a source named a glass but gave no data for it, the glass was taken from the catalogue by its exact
name; `glass_note` lists these. If several makers use the name, the
maker with most of the design's glasses was taken; the note says so, and names all makers where that was a tie.

Designs with a glass that stayed uncertain are not in the catalogue. Neither are designs known to lack their
aspheres, and designs whose origin does not allow redistribution.

## Limits

- Clear apertures and stop sizes are often derived from the f-number and field, because patents rarely state them.
- `image` is in the 133 files whose source states it, and need not be the best focus. `bfl_mm` always gives the
  paraxial focus for an infinite object.
- `object` is in the 51 files whose source states a finite object distance.
- Many projection and endoscope patents scale all lengths to a focal length of 1; their files do the same and say so
  in `description`. So do they for a stop that was derived because the patent prints none.
- The stop is the surface with `"stop": true`; 41 lenses have none.
- A patent example is not necessarily the lens that was sold.

## Sources and licences

| Collection | Lenses | Licence |
|---|---:|---|
| [os-optics-lens](https://github.com/JunLin615/os-optics-lens) | 1,716 | MIT; 308 of them come from [lens-designs.com](https://www.lens-designs.com/) (MIT) |
| [OpticsDatabase](https://github.com/amegahed/OpticsDatabase) | 177 | MIT; 159 of them are Edmund Optics catalogue lenses |
| [LensLibrary](https://github.com/nzhagen/LensLibrary) | 77 | MIT |
| [lensed](https://github.com/sethgjosephson/lensed) | 29 | Apache-2.0 |
| `patents` | 62 | transcribed for Taffeta from the printed tables of 14 US patents; Taffeta's own licence |

The files were changed from their originals: converted to Taffeta's format, glasses renamed to Taffeta's
catalogues, focal lengths recomputed. The licence texts are in [licenses/](licenses/) and must stay with the
files. Product and glass names are trademarks of their owners.

The prescriptions in `achromat` come from Edmund Optics, which has not reviewed or endorsed these files. For
purchasing or production, use Edmund's current data; see
[Edmund-Optics-NOTICE.txt](licenses/Edmund-Optics-NOTICE.txt).
