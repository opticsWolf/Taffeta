//! Coating materials: dispersion models of thin films, one JSON file each.
//!
//! A [`FilmRecord`] holds a navette model and its parameters, fitted to
//! published optical constants or a published table itself (`Ag-table`), with the source, the fit quality and the known
//! limits. `docs/film-format.md` describes the fields. The files of this
//! crate's `data/film` are compiled in: [`films`] lists them, [`film`] gives
//! one as a [`Material`], and [`film_library`] all of them.
//!
//! ```
//! let tio2 = taffeta_materials::film("TiO2")?;
//! assert!((tio2.n(550.0) - 2.3465).abs() < 1e-4);
//! // The model is not extrapolated beyond the data it was fitted to.
//! assert!(tio2.nk_checked(20_000.0).is_err());
//! # Ok::<(), taffeta_materials::Error>(())
//! ```
//!
//! The films are not part of [`presets`](crate::presets()): `SiO2` there is
//! bulk fused silica, here it is an evaporated film.

use std::path::Path;
use std::sync::{Arc, LazyLock};

use navette::materials::Dispersion;
use navette::structure::specs::MaterialSpec;
use ndarray::{Array1, ArrayView1};
use serde::{Deserialize, Serialize};
use taffeta_core::fresnel::Index;
use taffeta_core::material::{Material, MaterialLibrary};

use crate::{Error, NavetteMaterial, Result};

/// The value of [`FilmRecord::format`].
pub const FILM_FORMAT: &str = "taffeta-film";
/// The format version this build writes and reads.
pub const FILM_FORMAT_VERSION: u32 = 1;
/// The catalogue scope of the films in [`film_library`].
pub const FILM_CATALOGUE: &str = "films";

macro_rules! film_files {
    ($($name:literal),* $(,)?) => {
        /// The built-in files, by name.
        const FILES: &[(&str, &str)] = &[$(($name, include_str!(concat!("../data/film/", $name, ".json")))),*];
    };
}

film_files![
    "AZO",
    "Ag",
    "Ag-table",
    "Al",
    "Al-table",
    "Al2O3",
    "Au",
    "Cr",
    "GdF3",
    "HfO2",
    "HfO2-dense",
    "ITO",
    "ITO-NIR",
    "LaF3",
    "MgF2",
    "Nb2O5",
    "NdF3",
    "Ni",
    "NiCr",
    "SiO2",
    "Ta2O5",
    "TiO2",
    "TiO2-ALD",
    "Y2O3",
    "Y2O3-bulk",
    "YF3",
    "YbF3",
    "ZnS",
    "ZnSe",
    "ZrO2",
    "ZrO2-bulk",
];

/// What the optical constants were measured on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum FilmForm {
    /// A thin film.
    Film,
    /// A bulk crystal; not meant for coatings.
    Bulk,
}

/// How well the model follows its source, over the whole range.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FilmFit {
    /// Root mean square error of `n`, if there were data to compare with.
    pub rms_n: Option<f64>,
    /// Root mean square error of `k`, if there were data to compare with.
    pub rms_k: Option<f64>,
    /// A short verdict, e.g. `good` or `poor below 550 nm`; `table` for a
    /// published table, which is not a fit.
    pub quality: String,
}

/// Where the optical constants come from.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FilmSource {
    /// The publication or data sheet.
    pub reference: String,
    /// Its DOI, if it has one.
    pub doi: Option<String>,
    /// Where the numbers were read from.
    pub data: String,
}

/// One coating material: a dispersion model with its origin and limits.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FilmRecord {
    /// Always [`FILM_FORMAT`].
    pub format: String,
    /// The format version, [`FILM_FORMAT_VERSION`].
    pub version: u32,
    /// The unique name, equal to the file name.
    pub name: String,
    /// The chemical formula.
    pub formula: String,
    /// Film or bulk crystal.
    pub form: FilmForm,
    /// How the sample was made.
    pub process: String,
    /// The wavelength range of the model in nm; it is not used outside it. This
    /// is the range of the fit unless the notes say otherwise.
    pub range_nm: [f64; 2],
    /// The navette model and its parameters, energies in eV.
    pub optical: MaterialSpec,
    /// How well the model follows its source.
    pub fit: FilmFit,
    /// Where the optical constants come from.
    pub source: FilmSource,
    /// Known limits; read them before using a film.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub notes: Option<String>,
}

impl FilmRecord {
    /// Parse a JSON document.
    ///
    /// # Errors
    /// [`Error::Invalid`] if the text is not a film record of a known version.
    pub fn from_json(origin: &str, text: &str) -> Result<Self> {
        let invalid = |message: String| Error::Invalid {
            origin: origin.to_owned(),
            message,
        };
        let record: Self = serde_json::from_str(text).map_err(|error| invalid(error.to_string()))?;
        if record.format != FILM_FORMAT || record.version != FILM_FORMAT_VERSION {
            return Err(invalid(format!(
                "expected `{FILM_FORMAT}` version {FILM_FORMAT_VERSION}, got `{}` version {}",
                record.format, record.version
            )));
        }
        Ok(record)
    }

    /// The material. Outside [`Self::range_nm`] its index is NaN, and
    /// [`Material::nk_checked`] and a coating solve report an error.
    ///
    /// # Errors
    /// [`Error::Invalid`] if the range is not usable, or navette refuses the
    /// model or its parameters.
    pub fn material(&self) -> Result<Arc<dyn Material>> {
        let invalid = |message: String| Error::Invalid {
            origin: self.name.clone(),
            message,
        };
        let [lo_nm, hi_nm] = self.range_nm;
        if !(lo_nm > 0.0 && lo_nm < hi_nm && hi_nm.is_finite()) {
            return Err(invalid(format!(
                "`range_nm` [{lo_nm}, {hi_nm}] is not a wavelength range"
            )));
        }
        // navette reads the parameters at every call, so a bad one shows here.
        let probe = [lo_nm, (lo_nm * hi_nm).sqrt(), hi_nm];
        let indices = self.optical.evaluate(&probe).map_err(&invalid)?;
        for (index, wavelength_nm) in indices.iter().zip(probe) {
            if !(index.re.is_finite() && index.im.is_finite() && index.im >= 0.0) {
                return Err(invalid(format!("the model gives {index} at {wavelength_nm} nm")));
            }
        }
        let model = FilmModel {
            spec: self.optical.clone(),
            lo_nm,
            hi_nm,
        };
        Ok(Arc::new(
            NavetteMaterial::new(self.name.as_str(), model).with_validity(lo_nm, hi_nm),
        ))
    }
}

/// A navette model given as data, NaN outside its range.
#[derive(Debug, Clone, PartialEq)]
struct FilmModel {
    spec: MaterialSpec,
    lo_nm: f64,
    hi_nm: f64,
}

impl Dispersion for FilmModel {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        let inside = |nm: &f64| (self.lo_nm..=self.hi_nm).contains(nm);
        let mut out = Array1::from_elem(wavelength_nm.len(), Index::new(f64::NAN, 0.0));
        let grid: Vec<f64> = wavelength_nm.iter().copied().filter(inside).collect();
        // `evaluate` refuses an empty grid; the parameters were checked when
        // the material was built.
        if let Ok(indices) = self.spec.evaluate(&grid) {
            let slots = out.iter_mut().zip(wavelength_nm).filter(|(_, nm)| inside(nm));
            for ((slot, _), index) in slots.zip(indices) {
                *slot = index;
            }
        }
        out
    }
}

static FILMS: LazyLock<Vec<FilmRecord>> = LazyLock::new(|| {
    let parse = |&(name, text): &(&str, &str)| {
        // The files are compiled in, and a test loads every one of them.
        let record = FilmRecord::from_json(name, text);
        debug_assert!(record.is_ok(), "{record:?}");
        record.ok()
    };
    FILES.iter().filter_map(parse).collect()
});

static LIBRARY: LazyLock<MaterialLibrary> = LazyLock::new(|| {
    let mut library = MaterialLibrary::new();
    for record in films() {
        let material = record.material();
        debug_assert!(material.is_ok(), "{material:?}");
        if let Ok(material) = material {
            library.insert_in(FILM_CATALOGUE, material);
        }
    }
    library
});

/// The built-in films with their sources, ranges and notes, sorted by name.
#[must_use]
pub fn films() -> &'static [FilmRecord] {
    &FILMS
}

/// The built-in films as materials, in the [`FILM_CATALOGUE`] scope.
///
/// Extending [`presets`](crate::presets()) with this library makes an unscoped
/// lookup of `SiO2` find the film instead of fused silica; look up with a
/// scope where that matters.
#[must_use]
pub fn film_library() -> MaterialLibrary {
    LIBRARY.clone()
}

/// The built-in film called `name`, ignoring ASCII case.
///
/// # Errors
/// [`Error::Core`] if there is none; the message suggests a similar name.
pub fn film(name: &str) -> Result<Arc<dyn Material>> {
    Ok(LIBRARY.require(name)?)
}

/// Read one film file.
///
/// # Errors
/// [`Error::Io`] if the file cannot be read, [`Error::Invalid`] if it is not a
/// film record.
pub fn load_film(path: &Path) -> Result<FilmRecord> {
    let text = std::fs::read_to_string(path).map_err(|error| Error::Io {
        path: path.to_owned(),
        message: error.to_string(),
    })?;
    FilmRecord::from_json(&path.display().to_string(), &text)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    fn data_dir() -> std::path::PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("data/film")
    }

    #[test]
    fn every_file_of_the_folder_is_built_in_and_loads() {
        let mut on_disk: Vec<String> = std::fs::read_dir(data_dir())
            .unwrap()
            .map(|entry| entry.unwrap().path().file_stem().unwrap().to_str().unwrap().to_owned())
            .collect();
        on_disk.sort();
        let names: Vec<&str> = films().iter().map(|record| record.name.as_str()).collect();
        assert_eq!(names, on_disk);
        let library = film_library();
        for (record, (file, text)) in films().iter().zip(FILES) {
            assert_eq!(&record.name, file);
            assert!(library.resolve(file, &[FILM_CATALOGUE]).is_some(), "{file}");
            assert_eq!(&load_film(&data_dir().join(format!("{file}.json"))).unwrap(), record);
            // Nothing of the file is lost.
            let again: serde_json::Value = serde_json::to_value(record).unwrap();
            assert_eq!(
                again,
                serde_json::from_str::<serde_json::Value>(text).unwrap(),
                "{file}"
            );
        }
    }

    #[test]
    fn every_film_absorbs_or_is_clear_over_its_whole_range() {
        for record in films() {
            let [lo, hi] = record.range_nm;
            let grid: Vec<f64> = (0..=500).map(|i| lo + (hi - lo) * f64::from(i) / 500.0).collect();
            for (index, nm) in film(&record.name).unwrap().nk_on(&grid).iter().zip(&grid) {
                assert!(index.re > 0.0 && index.im >= 0.0, "{} {nm} nm: {index}", record.name);
            }
        }
    }

    /// Values of the Python package navette 0.13.0 for the same files.
    #[test]
    #[rustfmt::skip]
    fn each_model_kind_matches_navettes_python_package() {
        for (name, n, k) in [
            ("SiO2", 1.4728754912023088, 1.6193784438758903e-05),
            ("Al2O3", 1.6560459754610006, 3.0243347860576734e-06),
            ("TiO2", 2.34652197633701, 7.685843415773106e-07),
            ("ZnSe", 2.667285708742738, 1.9756320396661083e-08),
            ("ITO", 1.850010037145368, 0.009281106019644596),
            ("Ag", 0.04697105092800622, 3.4876310243399664),
            ("NiCr", 2.2960862062663363, 3.722675049259086),
            ("Ag-table", 0.05958208955223881, 3.5973671641791043),
            ("Al-table", 1.015191781988503, 6.6272830743027455),
        ] {
            let index = film(name).unwrap().nk(550.0);
            assert!((index.re - n).abs() < 1e-10 && (index.im - k).abs() < 1e-10, "{name}: {index}");
        }
    }

    #[test]
    fn the_model_is_not_extrapolated() {
        let film = film("HfO2").unwrap();
        assert_eq!(film.validity_nm(), Some((124.0, 1100.0)));
        assert!(film.nk_checked(1200.0).is_err());
        let grid = [100.0, 550.0, 1200.0, 600.0];
        let on_grid = film.nk_on(&grid);
        assert!(on_grid[0].re.is_nan() && on_grid[2].re.is_nan());
        assert_eq!((on_grid[1], on_grid[3]), (film.nk(550.0), film.nk(600.0)));
        assert!(film.nk_on(&[1200.0]).iter().all(|index| index.re.is_nan()));
    }

    #[test]
    fn a_name_is_found_in_any_case_and_a_wrong_one_gets_a_suggestion() {
        assert_eq!(film("tio2-ald").unwrap().name(), "TiO2-ALD");
        let error = film("TiO3").unwrap_err().to_string();
        assert!(error.contains("TiO2"), "{error}");
    }

    #[test]
    fn unusable_records_are_refused() {
        let text = FILES.iter().find(|(name, _)| *name == "SiO2").unwrap().1;
        let changed = |from: &str, to: &str| {
            assert!(text.contains(from));
            FilmRecord::from_json("test", &text.replace(from, to))
        };
        assert!(changed("\"version\": 1", "\"version\": 2").is_err());
        assert!(changed("taffeta-film", "taffeta-glass").is_err());
        assert!(changed("\"process\"", "\"proces\"").is_err());
        // These parse, but have no usable model.
        assert!(changed("\"UBF\"", "\"UBF9\"").unwrap().material().is_err());
        assert!(changed("\"osc\"", "\"osc2\"").unwrap().material().is_err());
        let mut record = FilmRecord::from_json("test", text).unwrap();
        record.range_nm = [4000.0, 120.0];
        assert!(record.material().is_err());
    }
}
