// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-io/src/glass.rs (MIT OR Apache-2.0),
// and OpticsLab @ c17e08a, crates/optics-glass/src/yaml_loader.rs (MIT OR Apache-2.0).
//! Materials for Taffeta: dispersion formulas, tables, air, thermal
//! coefficients and catalog readers.
//!
//! [navette](https://crates.io/crates/navette) (LGPL-3.0-or-later, a
//! dependency only — see `NOTICE.md`) owns the dispersion formulas: its
//! `Dispersion` trait evaluates a whole wavelength grid, and its `Model`
//! carries Cauchy, Sellmeier, Lorentz, Drude, Drude–Lorentz and the
//! constant and linearly interpolated table kernels. This crate is the seam
//! between that and Taffeta's [`taffeta_core::material::Material`]:
//!
//! - [`NavetteMaterial`] wraps any navette model as a named material with an
//!   optional validity range, evaluating one-point grids for `nk` and the
//!   whole grid for `nk_on`.
//! - [`dispersion`] builds navette's models where navette covers the equation
//!   ([`Cauchy`],
//!   [`SellmeierN`] with up to three terms,
//!   [`DrudeLorentz`]) and implements the ones it
//!   does not as `Dispersion` types of Taffeta's own (Schott, longer
//!   Sellmeier fits, the nine refractiveindex.info equations, Herzberger,
//!   Conrady, the Handbook of Optics and Extended forms).
//! - [`table`] is measured `n`/`k` samples: navette's clamped linear kernel,
//!   Taffeta's cubic spline for the smoother fit, and an explicit
//!   out-of-range policy.
//! - [`air`] is dry air (Edlén, Birch–Downs) at fixed temperature and
//!   pressure, rebuilt per environment by [`AirMaterial`];
//!   [`thermal`] is Schott's TIE-19 `dn/dT` over any model;
//!   [`model_glass`] fits a glass from `n_d` and `V_d` alone.
//! - [`optical_material`](mod@optical_material) is plastics, crystals, fused silica, adhesives and
//!   liquids, built in.
//! - [`glass_record`] is Taffeta's own glass definition, one JSON file per
//!   glass. Every catalogue glass in this crate is a [`GlassRecord`]: the
//!   vendor catalogues in `data/glass` ([`load_glass_dir`]), the glasses
//!   [`agf`] reads from Zemax `.agf` files, and the presets.
//! - [`mod@film`] is the coating materials: 31 film models with their
//!   sources and limits, built in from `data/film` and reached by name.
//! - [`refindex`] reads refractiveindex.info YAML into a
//!   [`taffeta_core::material::MaterialLibrary`].
//! - [`presets()`] is the small built-in reference set.
//!
//! Core keeps the dependency-free half — the `Material` trait, `Environment`,
//! `Constant`, `Vacuum`, the registry and the Fraunhofer lines — so a tracer
//! can depend on it without pulling in navette or `ndarray`.
//!
//! # Units and conventions
//!
//! Wavelengths are nm at every Taffeta API and become µm only inside the
//! classic glass formulas, which are published that way. Indices are complex
//! `n + ik` with `k >= 0` absorbing, `taffeta_core::fresnel::Index`. An index
//! a model cannot define is NaN, and
//! [`Material::nk_checked`](taffeta_core::material::Material::nk_checked)
//! reports it.
//!
//! # Changes from the sources
//!
//! OpticsLab's hand-rolled, line-oriented YAML scanner cannot read a real
//! database file (multi-block `DATA:`, block scalars, `wavelength_range`,
//! `REFERENCES`) and has no error positions, so [`refindex`] parses the
//! documented schema with `serde_yaml_ng` (the maintained fork of the
//! deprecated `serde_yaml`) and reports the block it failed on. The
//! refractiveindex.info database is not shipped: it is CC0 1.0 and lives in
//! the upstream `.references/Optiland/optiland/database` tree; the loaders read
//! it from wherever the caller points them.

use std::path::PathBuf;

pub mod adapter;
pub mod agf;
pub mod air;
pub mod dispersion;
pub mod film;
pub mod glass_record;
pub mod model_glass;
pub mod optical_material;
pub mod presets;
pub mod refindex;
pub mod table;
pub mod thermal;

pub use adapter::{BoxedDispersion, ConstantIndex, NavetteMaterial};
pub use agf::{AgfRecords, read_agf};
pub use air::{Air, AirMaterial, air_index};
pub use dispersion::{Cauchy, Conrady, DrudeLorentz, Herzberger, Oscillator, RefindexFormula, SellmeierN};
pub use film::{FilmForm, FilmRecord, film, film_library, films, load_film};
pub use glass_record::{GlassDirectory, GlassRecord, load_glass, load_glass_dir};
pub use model_glass::ModelGlass;
pub use optical_material::{
    MaterialClass, MaterialRecord, load_optical_material, optical_material, optical_material_library, optical_materials,
};
pub use presets::presets;
pub use refindex::{Directory, RefindexSource, load_refindex, load_refindex_dir, load_refindex_dir_in, parse_refindex};
pub use table::{Absorbing, Interpolation, OutOfRange, SampleTable, Table, TableError};
pub use thermal::{SchottThermal, Thermal, ThermalModel};

/// Errors from reading a material catalog.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// The file is not valid YAML.
    #[error("{origin}: {message}")]
    Yaml {
        /// The file or material the error belongs to.
        origin: String,
        /// What the YAML parser reported.
        message: String,
    },
    /// A required key is absent.
    #[error("{origin}: missing `{field}`")]
    MissingField {
        /// The file or material the error belongs to.
        origin: String,
        /// The key that is absent.
        field: String,
    },
    /// A required value does not have the shape or the range the format
    /// demands.
    #[error("{origin}: {message}")]
    Invalid {
        /// The file or material the error belongs to.
        origin: String,
        /// What is wrong.
        message: String,
    },
    /// The path could not be read.
    #[error("{path}: {message}")]
    Io {
        /// The path that failed.
        path: PathBuf,
        /// The operating-system error.
        message: String,
    },
    /// The material model itself was rejected.
    #[error(transparent)]
    Core(#[from] taffeta_core::Error),
}

/// Result alias using [`Error`].
pub type Result<T> = std::result::Result<T, Error>;

#[cfg(test)]
pub(crate) mod testkit {
    use navette::materials::Dispersion;
    use ndarray::Array1;
    use taffeta_core::fresnel::Index;

    /// The complex index of a model at one wavelength in nm.
    pub(crate) fn nk_at(model: &impl Dispersion, wavelength_nm: f64) -> Index {
        model
            .nk(Array1::from_vec(vec![wavelength_nm]).view())
            .first()
            .copied()
            .unwrap_or(Index::new(f64::NAN, 0.0))
    }

    /// The real index of a model at one wavelength in nm.
    pub(crate) fn n_at(model: &impl Dispersion, wavelength_nm: f64) -> f64 {
        nk_at(model, wavelength_nm).re
    }
}
