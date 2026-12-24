# Taffeta

Optical system design and ray tracing in Rust: lens systems, planar and waveguide optics,
diffractive and reflective systems, prismatic components, and any combination of them. Thin-film coatings and dispersion come from
[navette](https://crates.io/crates/navette).

> **Status: early development.** The APIs change from one commit to the next, and nothing is
> published on crates.io yet.

## Crates

| Crate | What it does |
|---|---|
| `taffeta-core` | Geometry (conic, even asphere, biconic/toroidal, XY polynomial, Zernike, Forbes Q-con/Q-bfs), apertures, frames and coordinate breaks, Snell/Fresnel/grating kernels, interactions (refractive, reflective, diffractive, thin lens), phase profiles, the `Material` and `Coating` traits, and polarization (Jones vectors and matrices, 3×3 polarization ray-tracing matrices). |
| `taffeta-materials` | Dispersion formulas on navette's `Dispersion` trait: Sellmeier, Cauchy, Schott and more, tabulated n/k, air, thermal coefficients, the model glass, the glass catalogues of seven vendors as one JSON file per glass, readers for those files, refractiveindex.info YAML and Zemax AGF catalogs, a set of reference glasses, and 31 coating materials by name (fitted models, and tables for silver and aluminium), see [docs/film-format.md](docs/film-format.md), and 199 optical plastics, crystals, fused silicas, adhesives and liquids, see [docs/material-format.md](docs/material-format.md). |
| `taffeta-coatings` | Multilayer coatings solved by navette (AR coatings, Bragg mirrors, partial mirrors), and `CoatingLut`, a precomputed (cos θ, λ) amplitude table for fast lookups inside traces. |
| `taffeta-seq` | Sequential tracer: system model with mirror folds, paraxial optics (EFL, BFL, pupils, ABCD), a real-ray trace with TIR and diffraction, fields and ray aiming, spot diagrams, ray fans and OPD. |
| `taffeta-waveguide` | Branching (non-sequential) tracer for planar and guided-wave systems: grating regions, guided order 0, graded out-couplers, partial-mirror cascades, Russian roulette, eyebox efficiency and uniformity. |
| `taffeta-io` | File formats: Zemax `.zmx` reader and writer into a format-neutral model. |
| `taffeta-glasscat` | Command-line converter from Zemax AGF catalogues and the Excel workbooks of Schott, Ohara, HOYA, CDGM, NHG, Hikari and Sumita to one JSON file per glass, see [docs/glass-format.md](docs/glass-format.md). |
| `taffeta-export` | Writers for viewing and mechanical work: glTF, 2-D sections as SVG, DXF, PNG and PDF, STEP and STL, with a command-line program. No other Rust crate of the engine depends on it. |
| `taffeta` | Top-level crate: system builders for lens, planar, diffractive and combined systems (in progress). |

## Lens catalogue

[data/lenses](data/lenses/README.md) holds 1,945 lens designs, mostly examples from patents: camera lenses,
eyepieces, microscope and endoscope objectives, projection and anamorphic lenses. Each is one self-contained
JSON file whose glasses are either entries of Taffeta's catalogues or stated by index and Abbe number.
`cargo run --release --example lens_catalogue -- tessar` loads and lists the matching ones.

## Conventions

- **Units:** lengths in millimetres, wavelengths in nanometres, plain `f64`, vectors from
  [nalgebra](https://nalgebra.org).
- **Surfaces** are composed of a geometry, an interaction, an optional coating, an optional aperture and a
  frame. An interaction returns weighted branches with the primary branch first:
  - the sequential tracer follows only the primary branch;
  - the waveguide tracer follows every branch.

  Total internal reflection is a branch, never an error.
- **Polarization** uses navette's thin-film convention: p̂ does not flip on reflection, so
  r_p = +r_s at normal incidence. Coating amplitudes from navette are used as they are.

## Building

```sh
cargo build --workspace
cargo test --workspace
cargo clippy --workspace --all-targets
```

The minimum supported Rust version is 1.88, the same as navette's, and the crates use edition 2024. Some
`taffeta-materials` tests read the refractiveindex.info database from a local Optiland checkout in
`.references/Optiland/`.

## Formatting

The code is formatted with `cargo fmt --all` (plain `cargo fmt` covers the default members), from the
`rustfmt.toml` at the repository root: edition 2024, 120 columns, stable options only. Run
`cargo fmt --all -- --check` before committing; it must be clean.

`#[rustfmt::skip]` is reserved for hand-aligned data tables — coefficient lists, fixture rows, Sobol
direction numbers — where the grouping of numbers across a line is what makes them readable. It is not a
way to keep a layout the formatter would not choose.

## Third-party code

Taffeta adapts code from [OpticsLab](https://github.com/AlexCri5an/optics-lab) and
[tpt-optics](https://github.com/tpt-solutions/tpt-optics), both MIT OR Apache-2.0. It uses
[Optiland](https://github.com/optiland/optiland) (MIT) as a design reference and a validation oracle, and
material data from [refractiveindex.info](https://refractiveindex.info) (CC0). Each adapted file names its
source in a header comment. See [NOTICE.md](NOTICE.md) for the sources, revisions and porting rules.

navette, which `taffeta-coatings` and `taffeta-materials` depend on, is licensed MPL-2.0, like Taffeta.
It is a dependency, not part of Taffeta's source.

## License

Taffeta is licensed under the [Mozilla Public License 2.0](LICENSE) (MPL-2.0). It is a file-level
copyleft: changes to Taffeta's own files stay under the MPL and must be shared when distributed, while code
that only uses Taffeta, including statically linked programs, may be under any licence.

The code adapted from OpticsLab, tpt-optics and Optiland remains under its MIT licence; the notices are in
[licenses/](licenses/) and [NOTICE.md](NOTICE.md).

### Contribution

Unless you explicitly state otherwise, any contribution intentionally submitted for inclusion in Taffeta is
licensed under the MPL-2.0, without any additional terms or conditions.
