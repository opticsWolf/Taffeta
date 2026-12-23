//! Optical materials outside the glass catalogues: plastics, crystals, fused
//! silica, adhesives and liquids, one JSON file each.
//!
//! A [`MaterialRecord`] holds a dispersion formula with its range and source.
//! `docs/material-format.md` describes the fields. The files of this crate's
//! `data/material` are compiled in: [`optical_materials`] lists them,
//! [`optical_material`] gives one as a [`Material`], and
//! [`optical_material_library`] all that have a dispersion formula.
//!
//! ```
//! use taffeta_materials::{optical_material, optical_materials};
//!
//! let lens = optical_material("PMMA")?;
//! assert!((lens.n(587.56) - 1.4925).abs() < 1e-4);
//!
//! // For most adhesives the maker prints one index and no dispersion. That is
//! // an error, not a guess; a constant index has to be asked for.
//! assert!(optical_material("NOA68").is_err());
//! let record = optical_materials().iter().find(|record| record.name == "NOA68");
//! let cement = record.and_then(|record| record.constant_index_material());
//! assert_eq!(cement.map(|cement| cement.n(587.56)), Some(1.54));
//! # Ok::<(), taffeta_materials::Error>(())
//! ```
//!
//! The formulas have no absorption: `k` is zero.

use std::path::Path;
use std::sync::{Arc, LazyLock};

use serde::{Deserialize, Serialize};
use taffeta_core::material::{Material, MaterialLibrary};

use crate::adapter::BoxedDispersion;
use crate::dispersion::RefindexFormula;
use crate::glass_record::{DispersionData, DispersionFormula, ThermoOptic};
use crate::thermal::{Thermal, ThermalModel};
use crate::{ConstantIndex, Error, NavetteMaterial, Result};

/// The value of [`MaterialRecord::format`].
pub const MATERIAL_FORMAT: &str = "taffeta-material";
/// The format version this build writes and reads.
pub const MATERIAL_FORMAT_VERSION: u32 = 1;

macro_rules! material_files {
    ($($class:literal: $($name:literal),* $(,)?;)*) => {
        /// The built-in files as folder, name and content.
        const FILES: &[(&str, &str, &str)] = &[$($(
            ($class, $name, include_str!(concat!("../data/material/", $class, "/", $name, ".json"))),
        )*)*];
    };
}

material_files![
    "plastic": "330R", "350R", "480R", "AD5503", "APL5013VH", "APL5014", "APL5014CL", "APL5014GH", "APL5014XH", "APL5015AL", "APL5016SL", "APL5514ML", "COC", "CR-39", "E48R", "EP10000", "EP3500", "EP4500", "EP5000", "EP6000", "EP7000", "EP7500", "EP8000", "EP9000", "F3500", "F4520", "F52R", "K22R", "K26R", "NAS-21", "OKP-A2", "OKP1", "OKP4", "OKP4HT", "OKP4HTL", "OPTOREZ-1330", "PC", "PEI", "PET", "PMMA", "PS", "RTV615", "SAN", "SP-1516", "SP-3810", "SP-5580", "SP5590", "Sylgard-184", "T62R";
    "crystal": "AgCl", "BaF2", "BBO-e", "BBO-o", "CaF2", "calcite-e", "calcite-o", "CdTe", "CsBr", "CsI", "GaAs", "Ge", "KBr", "KCl", "KDP-e", "KDP-o", "KRS-5", "KTP-alpha", "KTP-beta", "KTP-gamma", "LBO-alpha", "LBO-beta", "LBO-gamma", "LiF", "LiNbO3-e", "LiNbO3-o", "MgF2-e", "MgF2-o", "MgO", "NaCl", "NaF", "PbF2", "quartz-e", "quartz-o", "rutile-e", "rutile-o", "sapphire-e", "sapphire-o", "Si", "spinel", "SrF2", "TeO2-e", "TeO2-o", "YAG", "YVO4-e", "YVO4-o", "ZnS", "ZnSe";
    "fusedsilica": "fused-silica", "HPFS-7979", "HPFS-7980", "Infrasil", "Lithosil", "NIFS-A", "NIFS-V", "SK-1300", "SK-1310", "Suprasil", "Tosoh-ED-H", "Tosoh-ES";
    "adhesive": "Dymax-OP-29", "EPO-TEK-301", "EPO-TEK-MED-353ND", "Loctite-3526", "NBA107", "NBA108", "NBA108H", "NOA1315", "NOA132", "NOA1327", "NOA1328", "NOA133", "NOA1348", "NOA136", "NOA13685", "NOA1369", "NOA1375", "NOA13775", "NOA138", "NOA13825", "NOA139", "NOA141", "NOA142", "NOA1422", "NOA1422H", "NOA144", "NOA1442", "NOA1442H", "NOA145", "NOA1459", "NOA146H", "NOA147", "NOA148", "NOA1485", "NOA1492", "NOA1504", "NOA1533", "NOA160", "NOA161H", "NOA1622H", "NOA1624", "NOA1639H", "NOA165H", "NOA1665", "NOA168H", "NOA170", "NOA170C", "NOA170F", "NOA60", "NOA61", "NOA63", "NOA65", "NOA68", "NOA68T", "NOA68TH", "NOA68THA", "NOA71", "NOA72", "NOA73", "NOA74", "NOA74H", "NOA75", "NOA76", "NOA78", "NOA81", "NOA83H", "NOA83HA", "NOA84", "NOA85", "NOA85V", "NOA86", "NOA86H", "NOA86HA", "NOA86HO", "NOA86S", "NOA86TH", "NOA86TKH", "NOA86TLH", "NOA86UV", "NOA86UVH", "NOA87", "NOA88";
    "liquid": "Cargille-acrylic", "Cargille-acrylic-double", "Cargille-BK7", "Cargille-fused-silica-06350", "Cargille-fused-silica-50350", "glycerol", "IML150", "seawater", "water";
];

/// What kind of material a record describes. The lower-case name is the folder.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum MaterialClass {
    /// Moulding and casting polymers.
    Plastic,
    /// Crystals and semiconductors, including infrared materials.
    Crystal,
    /// Fused silica and fused quartz, by maker.
    FusedSilica,
    /// Cements and adhesives, in the cured state.
    Adhesive,
    /// Immersion and index-matching liquids.
    Liquid,
}

impl MaterialClass {
    /// Every class.
    pub const ALL: [Self; 5] = [
        Self::Plastic,
        Self::Crystal,
        Self::FusedSilica,
        Self::Adhesive,
        Self::Liquid,
    ];

    /// The catalogue scope of the class in [`optical_material_library`].
    #[must_use]
    pub fn catalogue(self) -> &'static str {
        match self {
            Self::Plastic => "plastics",
            Self::Crystal => "crystals",
            Self::FusedSilica => "fusedsilica",
            Self::Adhesive => "adhesives",
            Self::Liquid => "liquids",
        }
    }
}

/// A dispersion formula, λ in µm.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "model", rename_all = "lowercase", deny_unknown_fields)]
pub enum MaterialDispersion {
    /// A Zemax formula, as in the glass files.
    Zemax {
        /// The equation.
        formula: DispersionFormula,
        /// Its coefficients.
        coefficients: Vec<f64>,
    },
    /// A numbered formula of refractiveindex.info.
    RefractiveIndex {
        /// The number, 1–9.
        formula: u8,
        /// Its coefficients.
        coefficients: Vec<f64>,
    },
}

impl MaterialDispersion {
    fn model(&self) -> Result<BoxedDispersion> {
        match self {
            Self::Zemax { formula, coefficients } => DispersionData::new(*formula, coefficients.clone()).model(),
            Self::RefractiveIndex { formula, coefficients } => {
                Ok(BoxedDispersion::new(RefindexFormula::new(*formula, coefficients)?))
            }
        }
    }
}

/// An index printed without dispersion data.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SingleIndex {
    /// The index; for an adhesive, of the cured state.
    pub n: f64,
    /// Its wavelength in nm, if the source states one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wavelength_nm: Option<f64>,
}

/// Where the values come from.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MaterialSource {
    /// The publication or data sheet.
    pub reference: String,
    /// Its DOI, if it has one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub doi: Option<String>,
    /// Where the numbers were read from.
    pub data: String,
}

/// One plastic, crystal, fused silica, adhesive or liquid.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MaterialRecord {
    /// Always [`MATERIAL_FORMAT`].
    pub format: String,
    /// The format version, [`MATERIAL_FORMAT_VERSION`].
    pub version: u32,
    /// The kind of material, equal to the folder.
    pub class: MaterialClass,
    /// The unique name, equal to the file name.
    pub name: String,
    /// Other names of the same material.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub aliases: Vec<String>,
    /// The maker, for a commercial product.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub vendor: Option<String>,
    /// The chemical formula or kind of polymer.
    pub composition: String,
    /// The principal ray or axis of a birefringent crystal, which has one file for each.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub axis: Option<String>,
    /// The wavelength range of the formula, nm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub range_nm: Option<[f64; 2]>,
    /// The dispersion formula, if one is published.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dispersion: Option<MaterialDispersion>,
    /// Index at the d line, from the formula.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub n_d: Option<f64>,
    /// Abbe number `(n_d − 1)/(n_F − n_C)`, from the formula.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub v_d: Option<f64>,
    /// The index the maker prints.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub single_index: Option<SingleIndex>,
    /// The printed index of an adhesive before curing.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub uncured_index: Option<f64>,
    /// The temperature of the data in °C, if stated.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature_c: Option<f64>,
    /// The temperature dependence of the index.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thermo_optic: Option<ThermoOptic>,
    /// Density.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub density_g_per_cm3: Option<f64>,
    /// Where the values come from.
    pub source: MaterialSource,
    /// Known limits; read them before using a material.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub notes: Option<String>,
}

impl MaterialRecord {
    /// Parse a JSON document.
    ///
    /// # Errors
    /// [`Error::Invalid`] if the text is not a material record of a known version.
    pub fn from_json(origin: &str, text: &str) -> Result<Self> {
        let invalid = |message: String| Error::Invalid {
            origin: origin.to_owned(),
            message,
        };
        let record: Self = serde_json::from_str(text).map_err(|error| invalid(error.to_string()))?;
        if record.format != MATERIAL_FORMAT || record.version != MATERIAL_FORMAT_VERSION {
            return Err(invalid(format!(
                "expected `{MATERIAL_FORMAT}` version {MATERIAL_FORMAT_VERSION}, got `{}` version {}",
                record.format, record.version
            )));
        }
        Ok(record)
    }

    /// The material with its dispersion, range and thermal model.
    ///
    /// # Errors
    /// [`Error::Invalid`] if the record has no dispersion formula or no usable
    /// range, [`Error::Core`] if the coefficients are unusable.
    pub fn material(&self) -> Result<Arc<dyn Material>> {
        let invalid = |message: String| Error::Invalid {
            origin: self.name.clone(),
            message,
        };
        let Some(dispersion) = &self.dispersion else {
            return Err(invalid(match self.single_index {
                Some(index) => format!(
                    "only a single index, {}, is published, without dispersion; \
                     use `constant_index_material` if that is enough",
                    index.n
                ),
                None => "the record has no index data".to_owned(),
            }));
        };
        let [lo, hi] = self
            .range_nm
            .filter(|[lo, hi]| *lo > 0.0 && lo < hi && hi.is_finite())
            .ok_or_else(|| invalid("`range_nm` is missing or not a wavelength range".to_owned()))?;
        let model = dispersion.model()?;
        let thermal = self.thermo_optic.as_ref();
        Ok(match thermal.and_then(ThermoOptic::schott) {
            Some(schott) => {
                let mut material =
                    Thermal::new(self.name.as_str(), model, ThermalModel::Schott(schott)).with_validity(lo, hi);
                if let Some(celsius) = thermal.and_then(|thermal| thermal.reference_temperature_c) {
                    material = material.with_reference_c(celsius);
                }
                Arc::new(material)
            }
            None => Arc::new(NavetteMaterial::new(self.name.as_str(), model).with_validity(lo, hi)),
        })
    }

    /// The printed index as a material without dispersion, for a record that has
    /// one. In the visible, the index of a typical adhesive varies by about ±0.01.
    #[must_use]
    pub fn constant_index_material(&self) -> Option<Arc<dyn Material>> {
        let index = self.single_index?;
        Some(Arc::new(ConstantIndex::real(index.n).material(self.name.as_str())))
    }

    fn is_called(&self, name: &str) -> bool {
        std::iter::once(&self.name)
            .chain(&self.aliases)
            .any(|own| own.eq_ignore_ascii_case(name))
    }
}

static MATERIALS: LazyLock<Vec<MaterialRecord>> = LazyLock::new(|| {
    let parse = |&(_, name, text): &(&str, &str, &str)| {
        // The files are compiled in, and a test loads every one of them.
        let record = MaterialRecord::from_json(name, text);
        debug_assert!(record.is_ok(), "{record:?}");
        record.ok()
    };
    FILES.iter().filter_map(parse).collect()
});

static LIBRARY: LazyLock<MaterialLibrary> = LazyLock::new(|| {
    let mut library = MaterialLibrary::new();
    for record in optical_materials().iter().filter(|record| record.dispersion.is_some()) {
        let material = record.material();
        debug_assert!(material.is_ok(), "{material:?}");
        if let Ok(material) = material {
            for name in std::iter::once(&record.name).chain(&record.aliases) {
                library.insert_as_in(record.class.catalogue(), name, Arc::clone(&material));
            }
        }
    }
    library
});

/// The built-in plastics, crystals, fused silicas, adhesives and liquids, by class and name.
#[must_use]
pub fn optical_materials() -> &'static [MaterialRecord] {
    &MATERIALS
}

/// Every built-in material with a dispersion formula, under its name and
/// aliases, in the scope of its class ([`MaterialClass::catalogue`]).
///
/// Extend [`presets`](crate::presets()) with it to use these materials in a design.
#[must_use]
pub fn optical_material_library() -> MaterialLibrary {
    LIBRARY.clone()
}

/// The built-in material called `name` or with that alias, ignoring ASCII case.
///
/// # Errors
/// [`Error::Core`] if there is none; the message suggests a similar name.
/// [`Error::Invalid`] if only a single index is published for it.
pub fn optical_material(name: &str) -> Result<Arc<dyn Material>> {
    match optical_materials().iter().find(|record| record.is_called(name)) {
        Some(record) => record.material(),
        None => Ok(LIBRARY.require(name)?),
    }
}

/// Read one material file.
///
/// # Errors
/// [`Error::Io`] if the file cannot be read, [`Error::Invalid`] if it is not a
/// material record.
pub fn load_optical_material(path: &Path) -> Result<MaterialRecord> {
    let text = std::fs::read_to_string(path).map_err(|error| Error::Io {
        path: path.to_owned(),
        message: error.to_string(),
    })?;
    MaterialRecord::from_json(&path.display().to_string(), &text)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::collections::HashMap;

    use taffeta_core::material::Environment;

    use super::*;

    const D: f64 = 587.5618;

    fn record(name: &str) -> &'static MaterialRecord {
        optical_materials().iter().find(|record| record.name == name).unwrap()
    }

    #[test]
    fn every_file_of_the_folders_is_built_in() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("data/material");
        let mut on_disk = Vec::new();
        for folder in std::fs::read_dir(&root).unwrap() {
            for file in std::fs::read_dir(folder.unwrap().path()).unwrap() {
                on_disk.push(file.unwrap().path());
            }
        }
        on_disk.sort();
        let mut built_in: Vec<_> = FILES
            .iter()
            .map(|(class, name, _)| root.join(class).join(format!("{name}.json")))
            .collect();
        built_in.sort();
        assert_eq!(built_in, on_disk);
        assert_eq!(optical_materials().len(), FILES.len());
        for (record, (class, name, text)) in optical_materials().iter().zip(FILES) {
            assert_eq!(&record.name, name);
            assert_eq!(serde_json::to_value(record.class).unwrap(), *class);
            // Nothing of the file is lost.
            assert_eq!(
                serde_json::to_value(record).unwrap(),
                serde_json::from_str::<serde_json::Value>(text).unwrap(),
                "{name}"
            );
        }
        let path = root.join("plastic/PMMA.json");
        assert_eq!(&load_optical_material(&path).unwrap(), record("PMMA"));
    }

    #[test]
    fn a_name_belongs_to_one_material() {
        let mut owner = HashMap::new();
        for record in optical_materials() {
            for name in std::iter::once(&record.name).chain(&record.aliases) {
                let previous = owner.insert(name.to_ascii_lowercase(), &record.name);
                assert_eq!(previous, None, "{name}");
            }
        }
    }

    #[test]
    fn every_formula_gives_an_index_over_its_range_and_the_stated_n_d_and_v_d() {
        let library = optical_material_library();
        for record in optical_materials() {
            assert!(
                record.dispersion.is_some() || record.single_index.is_some(),
                "{}",
                record.name
            );
            let found = library.resolve(&record.name, &[record.class.catalogue()]);
            assert_eq!(found.is_some(), record.dispersion.is_some(), "{}", record.name);
            let (Ok(material), Some([lo, hi])) = (record.material(), record.range_nm) else {
                continue;
            };
            for i in 0..=500 {
                let nm = lo + (hi - lo) * f64::from(i) / 500.0;
                let index = material.nk(nm);
                assert!(
                    index.re > 1.0 && index.re < 5.0 && index.im == 0.0,
                    "{} {nm}",
                    record.name
                );
            }
            if let (Some(n_d), Some(v_d)) = (record.n_d, record.v_d) {
                let n = material.n(D);
                let v = (n - 1.0) / (material.n(486.1327) - material.n(656.2725));
                assert!(
                    (n - n_d).abs() < 1e-6 && (v - v_d).abs() < 2e-3,
                    "{}: {n} {v}",
                    record.name
                );
            }
        }
    }

    /// Values printed by the makers or in the original papers.
    #[test]
    #[rustfmt::skip]
    fn the_formulas_meet_printed_indices() {
        for (name, nm, printed, tolerance) in [
            ("K26R", D, 1.535, 5e-4),         // Zeon data sheet
            ("OKP4", D, 1.607, 5e-4),         // Osaka Gas Chemicals, likewise the next two
            ("OKP4HT", D, 1.632, 5e-4),
            ("OKP1", D, 1.642, 5e-4),
            ("COC", D, 1.533, 1e-3),          // TOPAS 5013
            ("NOA61", 435.8, 1.5754, 5e-4),   // Norland data sheet
            ("NOA61", 589.6, 1.5594, 5e-4),
            ("NOA61", 643.8, 1.5562, 5e-4),
            ("NOA65", 365.0, 1.5487, 1e-4),   // Thorlabs
            ("NOA65", 1064.8, 1.51112, 1e-4),
            ("NOA81", 546.0, 1.5692, 1e-3),   // UCF dissertation
            ("HPFS-7980", 184.95, 1.575017, 3e-6), // the makers' data sheets
            ("HPFS-7980", 1128.95, 1.448866, 3e-6),
            ("HPFS-8655", 184.95, 1.575091, 3e-6),
            ("HPFS-7979", 2326.05, 1.433027, 3e-6),
            ("Lithosil-Q1", 193.0, 1.56080, 1e-5),
            ("Lithosil", 2325.59, 1.43290, 1e-5),
            ("NIFS-V", 193.4, 1.56020, 1e-5),
            ("NIFS-U", 193.4, 1.56013, 1e-5),
            ("Tosoh-ES", 248.0, 1.50865, 1e-5),
            ("Tosoh-ED-H", 248.0, 1.50876, 1e-5),
        ] {
            let n = optical_material(name).unwrap().n(nm);
            assert!((n - printed).abs() < tolerance, "{name} {nm} nm: {n}");
        }
    }

    #[test]
    fn a_plastic_follows_the_temperature() {
        let plastic = optical_material("APL5014").unwrap();
        let at = |temperature_c| {
            let environment = Environment {
                temperature_c,
                pressure_pa: 101_325.0,
            };
            plastic.nk_env(D, &environment).re
        };
        let slope = (at(60.0) - at(20.0)) / 40.0;
        assert!((-1.2e-4..-0.8e-4).contains(&slope), "{slope}");
    }

    #[test]
    fn an_adhesive_without_dispersion_is_not_guessed() {
        let error = optical_material("NOA 68").unwrap_err().to_string();
        assert!(
            error.contains("1.54") && error.contains("without dispersion"),
            "{error}"
        );
        let adhesive = record("NOA68");
        assert_eq!(adhesive.constant_index_material().unwrap().n(450.0), 1.54);
        // The low-index grades are named after the liquid.
        let low = record("NOA133");
        assert_eq!((low.uncured_index, low.single_index.unwrap().n), (Some(1.33), 1.37));
        assert!(record("CaF2").constant_index_material().is_none());
    }

    #[test]
    fn names_ignore_case_and_a_wrong_one_gets_a_suggestion() {
        assert_eq!(optical_material("polystyr").unwrap().name(), "PS");
        assert_eq!(optical_material("CAF2").unwrap().name(), "CaF2");
        let error = optical_material("PMMB").unwrap_err().to_string();
        assert!(error.contains("PMMA"), "{error}");
        // A birefringent crystal has no index without a ray.
        assert!(optical_material("sapphire").is_err());
    }

    #[test]
    fn unusable_records_are_refused() {
        let text = FILES.iter().find(|(_, name, _)| *name == "PMMA").unwrap().2;
        let changed = |from: &str, to: &str| {
            assert!(text.contains(from), "{from}");
            MaterialRecord::from_json("test", &text.replace(from, to))
        };
        assert!(changed("\"version\": 1", "\"version\": 2").is_err());
        assert!(changed("taffeta-material", "taffeta-glass").is_err());
        assert!(changed("\"composition\"", "\"compositon\"").is_err());
        assert!(changed("\"refractiveindex\"", "\"cauchy\"").is_err());
        assert!(
            changed("\"formula\": 3", "\"formula\": 12")
                .unwrap()
                .material()
                .is_err()
        );
        assert!(
            changed("[420.0, 1620.0]", "[1620.0, 420.0]")
                .unwrap()
                .material()
                .is_err()
        );
    }
}
