# Third-party code and data

Taffeta copies and adapts code from the projects below. Every ported file
starts with a header comment naming the source repository, commit and path
(see [Porting rules](#porting-rules)).

| Source | Licence | Copyright | Revision | Used as |
|---|---|---|---|---|
| [OpticsLab](https://github.com/AlexCri5an/optics-lab) (`.references/OpticsLab/`) | MIT OR Apache-2.0 | OpticsLab Contributors | `c17e08a5a03196e93e16c7f5fcc1893b09e0c93c` | Code source |
| [tpt-optics](https://github.com/tpt-solutions/tpt-optics) (`.references/tpt-optics/`) | MIT OR Apache-2.0 | TPT Solutions | `2169dbe7b193d72d5e677fd3c4277e9119b4f05b` | Code source |
| [Optiland](https://github.com/optiland/optiland) (`.references/Optiland/`) | MIT | 2024 Kramer Harrison | `031cca3722b363f90b7180ee9ca71e87716cf5d8` | Design reference, validation oracle |
| [refractiveindex.info database](https://refractiveindex.info) (via Optiland) | CC0 1.0 | public domain | — | Material data |
| [navette](https://crates.io/crates/navette) | LGPL-3.0-or-later | opticsWolf | crates.io 0.10.0 | Dependency (coatings and thin films in taffeta-coatings; dispersion basis in taffeta-materials) |
| [ndarray](https://crates.io/crates/ndarray) | MIT OR Apache-2.0 | ndarray developers | crates.io 0.15 | Dependency (navette's grid type, taffeta-materials) |
| [serde_yaml_ng](https://crates.io/crates/serde_yaml_ng) | MIT | acatton and contributors | crates.io 0.10 | Dependency (taffeta-materials YAML loader) |

Code taken from MIT-licensed sources must keep its copyright and
permission notice. The full licence texts are in `.references/OpticsLab/LICENSE-MIT`,
`.references/OpticsLab/LICENSE-APACHE`, `.references/tpt-optics/LICENSE-MIT`,
`.references/tpt-optics/LICENSE-APACHE` and `.references/Optiland/LICENSE`.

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
