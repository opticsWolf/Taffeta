# Third-party code and data

Taffeta copies and adapts code from the projects below. Every ported file
starts with a header comment naming the source repository, commit and path
(see [Porting rules](#porting-rules)).

| Source | Licence | Copyright | Revision | Used as |
|---|---|---|---|---|
| [OpticsLab](https://github.com/AlexCri5an/optics-lab) (`.references/OpticsLab/`) | MIT OR Apache-2.0 | OpticsLab Contributors | `c17e08a5a03196e93e16c7f5fcc1893b09e0c93c` | Code source |
| [tpt-optics](https://github.com/tpt-solutions/tpt-optics) (`.references/tpt-optics/`) | MIT OR Apache-2.0 | TPT Solutions | `2169dbe7b193d72d5e677fd3c4277e9119b4f05b` | Code source |
| [Optiland](https://github.com/optiland/optiland) (`.references/Optiland/`) | MIT | 2024 Kramer Harrison | `031cca3722b363f90b7180ee9ca71e87716cf5d8` | Design reference, validation oracle |
| [refractiveindex.info database](https://refractiveindex.info) | CC0 1.0 | public domain | — | Material data, including the visible Ag/Johnson and Al/Rakić subsets in `taffeta-coatings` |
| [navette](https://crates.io/crates/navette) | MPL-2.0 | opticsWolf | crates.io 0.13.0 | Dependency (coatings and thin films in taffeta-coatings; dispersion basis in taffeta-materials; colour and photometry in taffeta-color) |
| [pulp](https://github.com/sarah-quinones/pulp/) | MIT | sarah quiñones | crates.io 0.22.3 | Dependency (runtime SIMD dispatch in taffeta-seq). See [binary dependency notices](licenses/Pulp-dependencies-MIT.txt). |
| [ndarray](https://crates.io/crates/ndarray) | MIT OR Apache-2.0 | ndarray developers | crates.io 0.16 | Dependency (navette's grid type, taffeta-materials) |
| [serde_yaml_ng](https://crates.io/crates/serde_yaml_ng) | MIT | acatton and contributors | crates.io 0.10 | Dependency (taffeta-materials YAML loader) |
| [calamine](https://crates.io/crates/calamine) | MIT | Johann Tuffe and contributors | crates.io 0.38 | Dependency (Excel reader in the taffeta-glasscat converter) |
| [spade](https://crates.io/crates/spade) | MIT OR Apache-2.0 | Stefan Altmayer (Stoeoef) and contributors | crates.io 2.15 | Dependency (Delaunay source triangulation for Sobol ray tubes in taffeta-core) |
| [i_overlay](https://crates.io/crates/i_overlay) | MIT OR Apache-2.0 (deps i_float, i_shape, i_tree, i_key_sort: MIT) | Nail Sharipov (iShape-Rust) | crates.io 9.3 | Dependency (2-D polygon booleans in taffeta-waveguide beam tracer) |
| [kiddo](https://crates.io/crates/kiddo) | MIT OR Apache-2.0 | Scott Donnelly and contributors | crates.io 5.3.3 | Dependency (2-D k-d tree for adaptive KDE bandwidth estimation in taffeta-core) |
| [obvhs](https://github.com/DGriffin91/obvhs) | MIT OR Apache-2.0 | DGriffin91 and contributors | crates.io 0.4.0 | Dependency, opt-in (CWBVH broad-phase experiment in taffeta-waveguide behind its `obvhs` feature; `docs/obvhs-broadphase-report.md`) |
| [pbrt-v4](https://github.com/mmp/pbrt-v4) (`.references/pbrt-v4/`) | Apache-2.0 | Matt Pharr, Wenzel Jakob, and Greg Humphreys | `20e41fd83789f12550e2c31b2047898c9e20e46c` | Code source (hero-wavelength visible PDF/inverse CDF and secondary termination rule in taffeta-core) |
| [Mitsuba 3](https://github.com/mitsuba-renderer/mitsuba3) (`.references/mitsuba3/`) | BSD-3-Clause | Wenzel Jakob and contributors | `c174d23dd15e6761da0c4575788c1b90041301d0` | Code source (`sample_shifted` rotation and inverse-PDF weight convention in taffeta-core) |
| [Roboto](https://github.com/googlefonts/roboto) | Apache-2.0 | Google Inc. | v2.138 (`Roboto-Regular.ttf`) | Font in the PNG and PDF drawings of taffeta-export, cut down to Latin, Greek and common signs. Licence text beside it: `crates/taffeta-export/assets/Roboto-LICENSE.txt` |
| [resvg, usvg, tiny-skia](https://github.com/linebender/resvg) | MIT OR Apache-2.0, tiny-skia BSD-3-Clause | the Resvg Authors; tiny-skia: 2011 Google Inc., 2020 Yevhenii Reizner | crates.io 0.45.1 | Dependency, opt-in (PNG writer in taffeta-export behind its `png` feature) |
| [svg2pdf](https://github.com/typst/svg2pdf) | MIT OR Apache-2.0 | Laurenz Stampfl and Martin Haug | crates.io 0.13.0 | Dependency, opt-in (PDF writer in taffeta-export behind its `pdf` feature) |
| [earcutr](https://github.com/frewsxcv/earcutr) | ISC | 2016 Mapbox, 2018 Tree Cricket | crates.io 0.5 | Dependency (polygon triangulation in taffeta-export) |

## Glass catalogue data

`crates/taffeta-materials/data/glass` holds published property values of optical
glasses, converted by `taffeta-glasscat` from the catalogues of SCHOTT, OHARA,
HOYA, CDGM, NHG, HIKARI and SUMITA. Each file names the documents and editions it
was built from. The values remain the vendors' data, and glass names are their
trademarks; the vendors' files state no redistribution licence, and Taffeta's
own licence does not extend to this data. The vendors' current catalogues are
authoritative.

The folders `lzos`, `corning` and `irphotonics`, and two glasses in `cdgm`, have other sources: 51 LZOS glasses are formulas
fitted by Taffeta to indices from the refractiveindex.info database (CC0), and
`LZ_BF7`, `LZ_K100`, `H-QK3` and `H-LAF50A` are entries of old Zemax catalogues
distributed with [zemaxglass](https://github.com/nzhagen/zemaxglass), which state
"Reproduced here by permission of RadiantZemax". The Corning glasses have the same
source. `UVIR` is from the Zemax catalogue `IRPHOTONICS.AGF` of 2008, and the plastic
`OKP-A2` from `OSAKAGASCHEMICAL.AGF`, both read from public GitHub copies.

## Film material data

`crates/taffeta-materials/data/film` holds dispersion models that Taffeta fitted
to published optical constants, and two published tables, `Ag-table` and
`Al-table` (both CC0, refractiveindex.info). Most sources were
read from the refractiveindex.info database (CC0); the others are Merck Patinal
data sheets, a HORIBA technical note and printed figures. Each file names its
source.

## Optical material data

`crates/taffeta-materials/data/material` holds published formulas and indices of
plastics, crystals, fused silica, adhesives and liquids. Crystals, generic polymers and
matching liquids were read from the refractiveindex.info database (CC0), some
of them fitted by Taffeta. The commercial plastics come from the catalogue
`PLASTIC2022.AGF` distributed with [DeepLens](https://github.com/singer-yang/DeepLens)
(Apache-2.0), two generic ones from Zemax's `MISC` catalogue, and the adhesives
from data sheets of Norland Products, Epoxy Technology and Dymax, Thorlabs'
product page and a dissertation. The fused silicas are from data sheets of
Corning, SCHOTT Lithotec, Heraeus and Tosoh, the Nikon and OHARA catalogues and
Malitson's paper. Each file names its source. The values remain
their publishers' data, and product names are trademarks of their owners.

## Lens catalogue data

`data/lenses` holds lens prescriptions converted to Taffeta's format from five
collections: [os-optics-lens](https://github.com/JunLin615/os-optics-lens) (MIT),
[LensLibrary](https://github.com/nzhagen/LensLibrary) (MIT, Nathan Hagen),
[OpticsDatabase](https://github.com/amegahed/OpticsDatabase) (MIT, OpticExplorer),
[lensed](https://github.com/sethgjosephson/lensed) (Apache-2.0) and, through
os-optics-lens, [lens-designs.com](https://www.lens-designs.com/) (MIT, Dan
Reiley). The files were changed: they were converted, and glasses are named by
Taffeta's own catalogues. Most prescriptions are numerical examples from
published patents. Each file names its collection, its patent and the licence
texts that apply, which are in `data/lenses/licenses`. Taffeta's own licence does
not replace them.

The prescriptions in `data/lenses/achromat` are catalogue lenses of Edmund Optics and
come from Edmund Optics, which has not reviewed or endorsed them.

## Licence

Taffeta itself is licensed under the Mozilla Public License 2.0 (`LICENSE`).
The code adapted from OpticsLab and tpt-optics is used under the MIT option of
their dual licence, and the Optiland translations under its MIT licence. That
code keeps its copyright and permission notice: the full texts ship in
`licenses/` (`OpticsLab-MIT.txt`, `tpt-optics-MIT.txt`, `Optiland-MIT.txt`),
and each adapted file names its source in a header comment.

## Porting rules

1. Header comment on every ported or adapted file, for example:
   `// Adapted from OpticsLab @ c17e08a, crates/optics-core/src/conic.rs (MIT OR Apache-2.0).`
2. Don't carry over known defects; see the list below.
3. Code from Optiland is a translation, not a copy: note the Python module
   it follows in the header.
4. Check ported physics against Optiland reference data where possible.

## Known defects in the sources (don't port these)

- OpticsLab: the sequential tracer never applies `DiffractivePhaseSurface`
  (always Snell, `prescription.rs:909`); TIR aborts the trace with an error
  instead of reflecting.
- OpticsLab: non-sequential objects have one surface finish each, no
  gratings and no coatings, and intersection is a linear scan.
- tpt-optics: sequential surfaces are coaxial only (no tilts or decenters);
  the non-sequential tracer uses the ambient index on both sides, so it
  never refracts.
